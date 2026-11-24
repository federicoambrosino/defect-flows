/* Interactive companion page: renders the claims recorded by build_site.py and re-runs them in the
   browser through a Pyodide worker. */
(function () {
  "use strict";
  const DATA = JSON.parse(document.getElementById("e8-data").textContent);
  const CFG = DATA.config;

  // ------------------------------------------------------------------ utilities
  function esc(s) { return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;"); }
  function h(tag, attrs, ...kids) {
    const e = document.createElement(tag);
    if (attrs) for (const [k, v] of Object.entries(attrs)) {
      if (k === "class") e.className = v;
      else if (k === "html") e.innerHTML = v;
      else if (k.startsWith("on")) e.addEventListener(k.slice(2), v);
      else if (v !== null && v !== undefined) e.setAttribute(k, v);
    }
    for (const k of kids.flat()) if (k !== null && k !== undefined) e.append(k.nodeType ? k : document.createTextNode(k));
    return e;
  }
  function tex(latex, display) {
    const span = h(display ? "div" : "span");
    if (window.katex) {
      try { katex.render(latex, span, { displayMode: !!display, throwOnError: false, strict: "ignore" }); return span; }
      catch (e) { /* fall through */ }
    }
    span.textContent = latex;
    return span;
  }
  function inlineMath(node) {
    if (window.renderMathInElement) {
      renderMathInElement(node, { delimiters: [{ left: "$", right: "$", display: false }], throwOnError: false, strict: "ignore" });
    }
    return node;
  }
  function richText(s, tag) { const e = h(tag || "div"); e.innerHTML = s; return inlineMath(e); }

  const KW = new Set(("def return for in if elif else while import from as lambda not and or is None True False " +
    "with try except finally raise assert class yield break continue pass global nonlocal del").split(" "));
  function hlPython(src) {
    const re = /(#[^\n]*)|("""[\s\S]*?"""|'''[\s\S]*?'''|[rbfuRBFU]{0,2}"(?:\\.|[^"\\\n])*"|[rbfuRBFU]{0,2}'(?:\\.|[^'\\\n])*')|(@[\w.]+)|\b(\d+(?:\.\d+)?)\b|\b([A-Za-z_]\w*)\b/g;
    let out = "", last = 0, m;
    while ((m = re.exec(src))) {
      out += esc(src.slice(last, m.index));
      if (m[1]) out += `<span class="tok-c">${esc(m[1])}</span>`;
      else if (m[2]) out += `<span class="tok-s">${esc(m[2])}</span>`;
      else if (m[3]) out += `<span class="tok-d">${esc(m[3])}</span>`;
      else if (m[4]) out += `<span class="tok-n">${m[4]}</span>`;
      else if (m[5]) {
        const w = m[5];
        if (KW.has(w)) out += `<span class="tok-k">${w}</span>`;
        else if (src[re.lastIndex] === "(") out += `<span class="tok-f">${w}</span>`;
        else out += w;
      }
      last = re.lastIndex;
    }
    return out + esc(src.slice(last));
  }
  function codeBlock(src) { const pre = h("pre", { class: "code" }); pre.innerHTML = hlPython(src); return pre; }
  const fmtTime = (t) => t < 1 ? `${Math.round(t * 1000)} ms` : t < 90 ? `${t.toFixed(1)} s` : `${Math.floor(t / 60)} min ${Math.round(t % 60)} s`;

  // ------------------------------------------------------------------ report items
  function renderItems(items) {
    const box = h("div", { class: "items" });
    for (const it of items) {
      if (it.kind === "check") {
        const lab = inlineMath(h("span", { html: esc(it.label) }));
        box.append(h("div", { class: "chk " + (it.ok ? "ok" : "no") },
          h("span", { class: "mark" }, it.ok ? "✓" : "✗"),
          h("span", null, lab, it.detail ? h("span", { class: "det" }, "  — " + it.detail) : null)));
      } else if (it.kind === "text") {
        const d = richText(it.text, "div"); d.className = "it-text"; box.append(d);
      } else if (it.kind === "math") {
        const d = h("div", { class: "it-math" });
        if (it.caption) { const c = richText(it.caption, "div"); c.className = "cap"; d.append(c); }
        d.append(tex(it.latex, true));
        box.append(d);
      } else if (it.kind === "table") {
        const t = h("table", { class: "t" });
        t.append(h("tr", null, it.header.map((x) => inlineMath(h("th", { html: x })))));
        for (const r of it.rows) t.append(h("tr", null, r.map((x) => inlineMath(h("td", { html: x })))));
        const d = h("div", { class: "it-math" });
        if (it.caption) { const c = richText(it.caption, "div"); c.className = "cap"; d.append(c); }
        d.append(t);
        box.append(d);
      } else if (it.kind === "rep") {
        const d = h("div", { class: "rep" });
        const rt = richText(it.title + `  <span style="font-weight:400;color:var(--muted)">dimension vector (${it.dims.join(", ")})</span>`, "div");
        rt.className = "rt"; d.append(rt);
        if (it.note) d.append(richText(it.note, "div"));
        const g = h("div", { class: "grid" });
        for (const [k, v] of Object.entries(it.arrows)) g.append(h("div", { class: "mat" }, tex(k + " = " + v, true)));
        if (it.large) g.append(h("div", { class: "det" }, "matrices too large to display: see data/e8_defects_paper_gauge.json (or .wl)"));
        d.append(g);
        for (const [v, labs] of Object.entries(it.labels || {})) {
          if (!labs.length) continue;
          const row = h("div", { class: "lbl" }, h("span", { class: "v" }, "basis of "), tex(`V_{${v}}`, false), h("span", null, ":  "));
          labs.forEach((x, i) => { if (i) row.append(", "); row.append(tex(x, false)); });
          d.append(row);
        }
        box.append(d);
      }
    }
    return box;
  }

  // ------------------------------------------------------------------ engine (Pyodide worker)
  const Engine = {
    worker: null, ready: null, pending: {}, nextId: 1, env: null,
    setStatus(cls, text) {
      const p = document.getElementById("engine-pill");
      p.className = "pill " + cls;
      p.querySelector(".txt").textContent = text;
    },
    start() {
      if (this.ready) return this.ready;
      const src = document.getElementById("worker-src").textContent;
      // a module worker from a blob: URL works when the page is served over http(s); a page opened
      // from disk (file://) needs a data: URL instead.
      const makeWorker = (kind) => kind === "blob"
        ? new Worker(URL.createObjectURL(new Blob([src], { type: "text/javascript" })), { type: "module" })
        : new Worker("data:text/javascript;charset=utf-8," + encodeURIComponent(src), { type: "module" });
      this.worker = makeWorker(location.protocol === "file:" ? "data" : "blob");
      this.setStatus("loading", "starting …");
      const abs = (u) => new URL(u, location.href).href;
      const cfg = { pyodide_url: abs(CFG.pyodide_url), flint: CFG.flint.map((x) => /\.whl$/.test(x) ? abs(x) : x) };
      this.ready = new Promise((resolve, reject) => {
        this.worker.onmessage = (ev) => {
          const m = ev.data;
          if (m.type === "status") this.setStatus("loading", m.text);
          else if (m.type === "ready") {
            this.env = m.env;
            this.setStatus("ready", `ready · Pyodide ${m.env.pyodide} · python-flint ${m.env.python_flint} · ${m.env.modulus_bits}-bit primes`);
            resolve();
          } else if (m.type === "stdout") { const p = this.pending[m.id]; if (p && p.onStdout) p.onStdout(m.text); }
          else if (m.type === "result") { const p = this.pending[m.id]; delete this.pending[m.id]; if (p) p.resolve(JSON.parse(m.json)); }
          else if (m.type === "error") {
            if (m.id === null || m.id === undefined) { this.setStatus("error", "error: " + m.message.slice(0, 160)); reject(new Error(m.message)); }
            else { const p = this.pending[m.id]; delete this.pending[m.id]; if (p) p.reject(new Error(m.message)); }
          }
        };
        this.worker.onerror = (e) => {
          this.setStatus("error", "the Python engine could not start" + (e.message ? ": " + e.message : " in this browser"));
          reject(e);
        };
        this.worker.postMessage({ type: "init", cfg, sources: DATA.library });
      });
      document.getElementById("engine-start").disabled = true;
      return this.ready;
    },
    async call(msg, onStdout) {
      await this.start();
      const id = this.nextId++;
      return new Promise((resolve, reject) => {
        this.pending[id] = { resolve, reject, onStdout };
        this.worker.postMessage(Object.assign({ id }, msg));
      });
    },
    restart() {
      if (this.worker) this.worker.terminate();
      for (const p of Object.values(this.pending)) p.reject(new Error("engine restarted"));
      this.worker = null; this.ready = null; this.pending = {};
      for (const k of Object.keys(stepRuns)) delete stepRuns[k];
      this.setStatus("", "not started");
      document.getElementById("engine-start").disabled = false;
      document.querySelectorAll(".card .btn.run").forEach((b) => { if (b.dataset.live === "1") b.disabled = false; });
    },
  };

  // ------------------------------------------------------------------ claim cards
  const cardState = {};
  function statusBadge(state, ok, elapsed, live) {
    if (state === "running") return h("span", { class: "status run" }, "running …");
    if (ok === undefined) return h("span", { class: "status none" }, "not recorded");
    const what = live ? "live" : "recorded";
    return h("span", { class: "status " + (ok ? "pass" : "fail"), title: what }, (ok ? "✓ " : "✗ ") + what + (elapsed !== undefined ? " · " + fmtTime(elapsed) : ""));
  }
  function nChecks(items) { return items.filter((i) => i.kind === "check").length; }

  function makeCard(c) {
    const rec = c.recorded;
    const runBtn = h("button", { class: "btn run", "data-live": c.live ? "1" : "0", title: c.live ? "re-run this check in your browser" : "too heavy for the browser: python run_all.py" + (c.cost === "heavy" ? " --node4" : "") }, c.live ? "Run ▶" : "native only");
    if (!c.live) runBtn.disabled = true;
    const badge = h("span", null, statusBadge("idle", rec ? rec.ok : undefined, rec ? rec.elapsed : undefined, false));
    const head = h("div", { class: "head" }, h("span", { class: "cid" }, c.id), h("span", { class: "title" }, c.title),
      c.paper ? h("span", { class: "paper", title: "label in the paper" }, c.paper_number ? `(${c.paper_number})` : c.paper) : null, badge, runBtn);
    const statement = h("div", { class: "statement" }, tex(c.statement, true));
    const how = c.how ? richText(c.how, "div") : null;
    if (how) how.className = "how";
    const outBody = h("div", { class: "body" });
    const consoleBox = h("div", { class: "console", style: "display:none" });
    const meta = h("div", { class: "meta" });
    function showResult(res, live) {
      outBody.innerHTML = "";
      outBody.append(renderItems(res.items));
      if (!live && DATA.meta.recorded_date) meta.textContent = `recorded ${DATA.meta.recorded_date} · ${nChecks(res.items)} checks`;
      else if (live) meta.textContent = `run in your browser · ${nChecks(res.items)} checks · ${fmtTime(res.elapsed)}`;
      outBody.append(meta, consoleBox);
    }
    if (rec) showResult(rec, false);
    else outBody.append(h("div", { class: "meta" }, c.live ? "not recorded yet: press Run" : "not recorded: run python run_all.py" + (c.cost === "heavy" ? " --node4" : "") + " --record recorded/results.json"));
    const outDet = h("details", { open: "" }, h("summary", null, "Output"), outBody);
    const codeDet = h("details", null, h("summary", null, "Python code", h("span", { class: "src" }, c.module)), h("div", { class: "body" }, codeBlock(c.source)));
    const card = h("div", { class: "card", id: "claim-" + c.id }, head, statement, how, outDet, codeDet);
    async function run() {
      runBtn.disabled = true;
      const t0 = performance.now();
      badge.innerHTML = ""; badge.append(statusBadge("running"));
      const timer = setInterval(() => { badge.firstChild.textContent = `running … ${fmtTime((performance.now() - t0) / 1000)}`; }, 500);
      consoleBox.textContent = ""; consoleBox.style.display = "block";
      outDet.open = true;
      try {
        const res = await Engine.call({ type: "run", claim: c.id }, (s) => { consoleBox.textContent += s + "\n"; consoleBox.scrollTop = 1e9; });
        clearInterval(timer);
        showResult(res, true);
        badge.innerHTML = ""; badge.append(statusBadge("done", res.ok, res.elapsed, true));
        cardState[c.id] = res;
      } catch (e) {
        clearInterval(timer);
        badge.innerHTML = ""; badge.append(h("span", { class: "status fail" }, "✗ error"));
        consoleBox.textContent += "\n" + e.message;
      } finally {
        runBtn.disabled = false;
        updateSummary();
      }
    }
    runBtn.addEventListener("click", run);
    card.run = run;
    return card;
  }

  // ------------------------------------------------------------------ Dynkin diagram and node panel
  const POS = { 1: [55, 62], 3: [157, 62], 4: [259, 62], 5: [361, 62], 6: [463, 62], 7: [565, 62], 8: [667, 62], 2: [259, 152] };
  const EDGES = [[1, 3], [3, 4], [4, 5], [5, 6], [6, 7], [7, 8], [2, 4]];
  const SUB = "₀₁₂₃₄₅₆₇₈₉";
  function dynkin() {
    const NS = "http://www.w3.org/2000/svg";
    const svg = document.createElementNS(NS, "svg");
    svg.setAttribute("viewBox", "0 0 720 215");
    const mk = (tag, attrs, text) => { const e = document.createElementNS(NS, tag); for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v); if (text !== undefined) e.textContent = text; return e; };
    for (const [a, b] of EDGES) svg.append(mk("line", { x1: POS[a][0], y1: POS[a][1], x2: POS[b][0], y2: POS[b][1], stroke: "#9aa3b2", "stroke-width": 2 }));
    for (const a of [1, 2, 3, 4, 5, 6, 7, 8]) {
      const n = DATA.nodes[a];
      const g = mk("g", { class: "node", "data-node": a, transform: `translate(${POS[a][0]},${POS[a][1]})` });
      g.append(mk("circle", { r: 19 }));
      g.append(mk("text", { class: "lab", "text-anchor": "middle", dy: 6, "font-size": 18, "font-weight": 600, fill: "#1f4e8c" }, String(a)));
      const below = a === 2 ? 40 : -29;
      g.append(mk("text", { "text-anchor": "middle", y: below, "font-size": 17, fill: "#1f2328" }, "m" + SUB[n.mass_index]));
      g.append(mk("text", { "text-anchor": "middle", y: a === 2 ? 60 : 42, "font-size": 14, fill: "#5d6470", class: "halo" }, n.content_text));
      g.addEventListener("click", () => selectNode(a));
      svg.append(g);
    }
    svg.append(mk("text", { x: 420, y: 165, "font-size": 15, fill: "#5d6470" }, "Bourbaki labels; node 8 = D₁₊σ"));
    svg.append(mk("text", { x: 420, y: 187, "font-size": 15, fill: "#5d6470" }, "click a node for its data"));
    return svg;
  }
  function selectNode(a) {
    document.querySelectorAll(".dynkin .node").forEach((g) => g.classList.toggle("sel", +g.dataset.node === a));
    const n = DATA.nodes[a];
    const P = document.getElementById("nodepanel");
    P.innerHTML = "";
    P.append(h("h3", null, `Node ${a}`));
    const t = h("dl", { class: "np" });
    const row = (k, v) => t.append(h("dt", null, k), h("dd", null, v));
    row("defect", tex(n.defect, false));
    row("dimension vector", `(${n.dims.join(", ")})`);
    row("mass", tex(`\\begin{aligned}\\frac{m_{${n.mass_index}}}{m_1}&= ${n.mass_closed}\\\\ &= ${n.mass_value.toFixed(5)}\\end{aligned}`, true));
    row("neighbours", n.nbrs.join(", "));
    row("T-system", tex(n.tsys, true));
    if (n.trt1) row("loop traces", tex(`\\begin{aligned}\\mathrm{tr}\\,t_1&=${n.trt1}\\\\ \\mathrm{tr}\\,t_\\epsilon&=${n.trte}\\end{aligned}`, true));
    const links = h("div", { class: "meta" });
    if (n.construct) links.append(h("a", { href: "#claim-" + n.construct, onclick: () => flash(n.construct) }, "construction (" + n.construct + ")"), "  ·  ");
    links.append(h("a", { href: "#claim-" + n.tsystem, onclick: () => flash(n.tsystem) }, "T-system check (" + n.tsystem + ")"));
    P.append(t, links);
  }
  function flash(id) {
    const c = document.getElementById("claim-" + id);
    if (!c) return;
    c.classList.add("flash"); setTimeout(() => c.classList.remove("flash"), 1600);
  }

  // ------------------------------------------------------------------ explorer
  function explorerRows(rows, live) {
    const wrap = h("div");
    const showAll = h("input", { type: "checkbox" });
    const table = h("table", { class: "t" });
    function draw() {
      table.innerHTML = "";
      table.append(h("tr", null, ["Δ", "relation", "bound states", "certificate", "time"].map((x) => h("th", null, x))));
      for (const r of rows) {
        if (r.irreducible === true && !showAll.checked) continue;
        const tr = h("tr");
        tr.append(h("td", null, String(r.delta)));
        if (r.irreducible === true) {
          tr.append(h("td", { class: "det" }, "irreducible (certified: loops generate End V_σ, dim " + r.alg_dim + ")"), h("td"), h("td"));
        } else if (!r.found) {
          tr.append(h("td", null, r.irreducible === null ? "irreducibility not tested; no constituent found among the candidates" : "reducible; no constituent among the candidates"), h("td"), h("td"));
        } else {
          const rel = h("div", { class: "rel" }, tex(r.statement, true), tex(r.tstatement, false));
          tr.append(h("td", null, rel));
          const bs = h("td");
          (r.reading || []).forEach((x, i) => {
            if (x.mass === null) return;
            if (bs.childNodes.length) bs.append(h("br"));
            bs.append(x.mass === "0" ? "vacuum" : tex(x.mass, false), x.U ? tex(`\\ \\text{at}\\ U=${x.U}`, false) : " (no triangle)");
          });
          tr.append(bs);
          tr.append(h("td", { class: "det" }, r.identified ? `${r.identities} identities` : "partially identified"));
        }
        tr.append(h("td", { class: "det" }, fmtTime(r.elapsed || 0)));
        table.append(tr);
      }
    }
    showAll.addEventListener("change", draw);
    draw();
    const nred = rows.filter((r) => r.irreducible !== true).length;
    wrap.append(h("div", { class: "meta" }, h("span", { class: "tag " + (live ? "live" : "rec") }, live ? "computed in your browser" : "recorded"),
      `  ${rows.length} values of Δ, ${nred} reducible.  `, h("label", null, showAll, " show irreducible Δ too")), table);
    return wrap;
  }
  function explorer() {
    const box = h("div", { class: "box explorer" });
    const opt = (sel, v, t) => sel.append(h("option", { value: v }, t));
    const selA = h("select"), selB = h("select"), selD = h("select");
    for (const a of [8, 1, 7, 2, 6, 3, 5, 4]) { opt(selA, a, `${a}  (${DATA.nodes[a].content_text})`); opt(selB, a, `${a}  (${DATA.nodes[a].content_text})`); }
    opt(selD, "scan", "all Δ (scan)");
    for (let d = 0; d < 32; d++) opt(selD, d, String(d));
    selA.value = "8"; selB.value = "1";
    const go = h("button", { class: "btn" }, "Decompose ▶");
    const res = h("div", { class: "res" });
    const con = h("div", { class: "console", style: "display:none" });
    box.append(h("h3", null, "Explorer"),
      richText("Choose two nodes and a relative rotation: the code decomposes $T_a(\\Delta)\\,T_b(0)=\\mathcal D_{X_a}(\\zeta^{\\Delta/2}\\lambda)\\,\\mathcal D_{X_b}(\\lambda)$ and prints the certified relation. Recorded scans are shown immediately; <b>Decompose</b> recomputes in your browser.", "p"),
      h("div", { class: "controls" }, "a =", selA, "b =", selB, "Δ =", selD, go), con, res);
    function showRecorded() {
      res.innerHTML = "";
      const key = selA.value + "," + selB.value;
      const rec = DATA.explorer[key];
      if (rec) {
        let rows = rec;
        if (selD.value !== "scan") rows = rec.filter((r) => r.delta === +selD.value);
        res.append(explorerRows(rows, false));
      } else res.append(h("div", { class: "meta" }, "no recorded scan for this pair: press Decompose"));
    }
    [selA, selB, selD].forEach((s) => s.addEventListener("change", showRecorded));
    go.addEventListener("click", async () => {
      const a = +selA.value, b = +selB.value, delta = selD.value === "scan" ? null : +selD.value;
      const size = DATA.sizes[`${a},${b}`];
      if (size > 140 && !confirm(`The fused representation has ${size} dimensions; this may take long in the browser. Continue?`)) return;
      go.disabled = true; con.style.display = "block"; con.textContent = "";
      try {
        const rows = await Engine.call({ type: "explore", a, b, delta }, (s) => { con.textContent += s + "\n"; con.scrollTop = 1e9; });
        res.innerHTML = ""; res.append(explorerRows(rows, true));
      } catch (e) { con.textContent += "\n" + e.message; }
      finally { go.disabled = false; }
    });
    showRecorded();
    return box;
  }


  // ------------------------------------------------------------------ 3d plot of the asymptotic towers
  let plotlyPromise = null;
  function loadPlotly() {
    if (window.Plotly) return Promise.resolve(window.Plotly);
    if (!plotlyPromise) plotlyPromise = new Promise((resolve, reject) => {
      const s = h("script", { src: CFG.plotly_url, async: "" });
      s.onload = () => resolve(window.Plotly);
      s.onerror = () => { plotlyPromise = null; reject(new Error("could not load plotly.js from " + CFG.plotly_url)); };
      document.head.append(s);
    });
    return plotlyPromise;
  }
  const TW_PALETTE = ["#ff8a00", "#2fc52f", "#a04fd0", "#00a6a6", "#f07878"];
  const TW_BLUE = "#1c2fd8", TW_RED = "#e3241b", TW_GREY = "rgba(70,70,70,0.8)";
  const TW_NAME = { 8: "D(1+σ)", 1: "D(1+σ+ε)", 7: "D(1+2σ+ε)" };
  const TW_SUB = { 8: "1+σ", 1: "1+σ+ε", 7: "1+2σ+ε" };
  function towerTraces(a, d, alpha, visible) {
    const PER = 24, step = Math.PI / 16, mi = DATA.nodes[a].mass_index;
    const fmt = (x) => (x < 0 ? "−" : "") + Math.abs(x).toFixed(4);
    const groups = {};
    for (const [re, im, n0, n1, mult, col] of d.towers) {
      const key = col === -2 ? "blue" : col === -1 ? "red" : col === null ? "grey" : "c" + (col % TW_PALETTE.length);
      const g = groups[key] || (groups[key] = { x: [], y: [], z: [], text: [] });
      const label = `c/m<sub>${mi}</sub> = ${fmt(re)}${im < 0 ? "−" : "+"}${Math.abs(im).toFixed(4)}i,  ` +
        `S<sub>${n0}</sub>–S<sub>${n1}</sub>` + (mult !== 1 ? `,  multiplicity ${mult}` : "");
      const npt = PER * (n1 - n0 + 1);
      for (let j = 0; j <= npt; j++) {
        const th = (n0 + j / PER) * step, ca = Math.cos(alpha * th), sa = Math.sin(alpha * th);
        g.x.push(th / Math.PI); g.y.push(-(re * sa + im * ca)); g.z.push(-(re * ca - im * sa)); g.text.push(label);
      }
      g.x.push(null); g.y.push(null); g.z.push(null); g.text.push("");
    }
    const style = { grey: [TW_GREY, 2, "sub-leading"], blue: [TW_BLUE, 7, "blue: c = m a"], red: [TW_RED, 7, "red: c = w m a"] };
    TW_PALETTE.forEach((c, k) => { style["c" + k] = [c, 5, "least suppressed sub-leading"]; });
    const order = ["grey"].concat(TW_PALETTE.map((_, k) => "c" + k), ["blue", "red"]);
    return order.filter((k) => groups[k]).map((k) => Object.assign(groups[k], {
      type: "scatter3d", mode: "lines", name: style[k][2], showlegend: false, visible,
      line: { color: style[k][0], width: style[k][1] },
      hovertemplate: "θ/π=%{x:.3f}<br>Im f=%{y:.3f}<br>Re f=%{z:.3f}<br>%{text}<extra></extra>" }));
  }
  function drawTowers(div) {
    const T = DATA.towers, alpha = 8 / 15;
    const nodes = [8, 1, 7].filter((a) => T.nodes[a]);            // object keys would come out sorted
    const traces = [], owner = [];
    nodes.forEach((a, i) => towerTraces(a, T.nodes[a], alpha, i === 0).forEach((t) => { traces.push(t); owner.push(a); }));
    const title = (a) => `Ising, D<sub>${TW_SUB[a] || a}</sub> (node ${a}): towers θ ↦ (θ, Im f, Re f),  ` +
      `f = −(c/m<sub>${DATA.nodes[a].mass_index}</sub>) e<sup>iαθ</sup>,  α = 8/15`;
    const ax = { backgroundcolor: "white", gridcolor: "#DFE8F3", gridwidth: 2, linecolor: "#EBF0F8", showbackground: true, zerolinecolor: "#EBF0F8" };
    const cam = (type, eye, up) => ({ "scene.camera.projection.type": type, "scene.camera.eye": eye, "scene.camera.up": up });
    const layout = {
      title: { text: title(nodes[0]), font: { size: 15 }, x: 0.5, y: 0.985, yanchor: "top" },
      height: 800, margin: { l: 10, r: 10, t: 140, b: 10 }, paper_bgcolor: "white", hoverlabel: { align: "left" },
      scene: {
        xaxis: Object.assign({ title: { text: "θ/π" }, range: [0, 2] }, ax),
        yaxis: Object.assign({ title: { text: "Im f" }, range: [-1.1, 1.1] }, ax),
        zaxis: Object.assign({ title: { text: "Re f" } }, ax),
        aspectmode: "manual", aspectratio: { x: 2.4, y: 0.9, z: 1.25 },
        camera: { eye: { x: 1.7, y: -2.2, z: 1.05 }, up: { x: 0, y: 0, z: 1 } },
      },
      updatemenus: [
        { active: 0, direction: "down", showactive: true, x: 0, xanchor: "left", y: 1.13, yanchor: "top",
          buttons: nodes.map((a) => ({ method: "update", label: `${TW_NAME[a] || "node " + a}, node ${a}`,
            args: [{ visible: owner.map((b) => b === a) }, { "title.text": title(a) }] })) },
        { type: "buttons", direction: "right", showactive: true, x: 0.2, xanchor: "left", y: 1.13, yanchor: "top",
          buttons: [
            { method: "relayout", label: "3d", args: [cam("perspective", { x: 1.7, y: -2.2, z: 1.05 }, { x: 0, y: 0, z: 1 })] },
            { method: "relayout", label: "eye: (θ, Im f)", args: [cam("orthographic", { x: 0.001, y: 0.001, z: 2 }, { x: 0, y: 1, z: 0 })] },
            { method: "relayout", label: "suppression: (θ, Re f)", args: [cam("orthographic", { x: 0.001, y: -2, z: 0.001 }, { x: 0, y: 0, z: 1 })] },
            { method: "relayout", label: "end-on: (Re f, Im f)", args: [cam("orthographic", { x: -2, y: 0.001, z: 0.001 }, { x: 0, y: 1, z: 0 })] },
          ] },
      ],
      modebar: { orientation: "v" },
      annotations: [{ text: "blue: c = M<sub>a</sub> · red: c = w M<sub>a</sub> · coloured: least suppressed sub-leading · grey: other sub-leading.<br>" +
        "Drag to rotate; the buttons on the right give the exact (orthographic) projections.", align: "left",
        x: 0, xanchor: "left", xref: "paper", y: 1.04, yref: "paper", showarrow: false, font: { color: "#555", size: 11 } }],
    };
    return Plotly.newPlot(div, traces, layout, { displaylogo: false, toImageButtonOptions: { format: "png", scale: 2 }, responsive: true });
  }
  function towersPlot() {
    const T = DATA.towers;
    const box = h("div", { class: "box towers" });
    box.append(h("h3", null, "3d plot"));
    if (!T) { box.append(h("div", { class: "meta" }, "no tower data: python build_site.py --towers")); return box; }
    const n = (a) => T.nodes[a] ? T.nodes[a].towers.length : "?";
    box.append(richText(
      "Blue: $c=M_a$, the leading exponential in $S_0$. Red: $c=w\\,M_a$, $w=e^{-16\\pi i/15}$, the same exponential " +
      "continued once around $\\lambda=0$. Coloured: somewhere in its window, the least suppressed tower other than blue " +
      "and red, i.e. a prediction of which towers TCSA sees first (in the eye figure of the paper the colours are the " +
      "TCSA-identified towers instead). Grey: all other sub-leading towers. Here $M_a$ is the mass at node $a$: " +
      "$M_8=m_1$, $M_1=m_2$, $M_7=m_3$.", "p"),
    richText("The menu selects the defect; drag to rotate. The buttons give the orthographic projections: " +
      "$(\\theta,\\mathrm{Im}\\,f)$ is the eye, $(\\theta,\\mathrm{Re}\\,f)$ shows the suppression, and " +
      "$(\\mathrm{Re}\\,f,\\mathrm{Im}\\,f)$ is the view along $\\theta$, where each tower is an arc of a circle (axes not " +
      "to scale there). Hover over a curve for $c/M_a$, its sectors and, if it is not 1, its multiplicity.", "p"),
    h("div", { class: "meta" }, `Towers: D(1+σ) ${n(8)} (blue, red and ${n(8) - 2} sub-leading), D(1+σ+ε) ${n(1)}, ` +
      `D(1+2σ+ε) ${n(7)}. Data: recorded/towers.json, computed by e8defects/towers.py and checked by (towers) and (march) below.`));
    const plot = h("div", { class: "towers-plot" }, h("div", { class: "meta" }, "loading plotly.js …"));
    box.append(plot);
    let started = false;
    const go = () => {
      if (started) return; started = true;
      loadPlotly().then(() => { plot.innerHTML = ""; return drawTowers(plot); })
        .catch((e) => { started = false; plot.innerHTML = ""; plot.append(h("div", { class: "meta" }, e.message)); });
    };
    if ("IntersectionObserver" in window) {
      const obs = new IntersectionObserver((ents) => { if (ents.some((e) => e.isIntersecting)) { obs.disconnect(); go(); } },
        { rootMargin: "800px 0px" });
      obs.observe(box);
    } else go();
    return box;
  }

  // ------------------------------------------------------------------ guide: editable cells
  const stepRuns = {};
  function renderCellOutput(box, r, live) {
    box.innerHTML = "";
    if (!r) { box.append(h("div", { class: "meta" }, "not run yet")); return; }
    if (r.stdout) box.append(h("pre", { class: "out" }, r.stdout.replace(/\n$/, "")));
    if (r.items && r.items.length) box.append(renderItems(r.items));
    if (r.error) box.append(h("pre", { class: "err" }, r.error));
    box.append(h("div", { class: "meta" }, (live ? "ran in your browser" : "recorded output") + " · " + fmtTime(r.elapsed || 0)));
  }
  function makeCell(step, block, index, cells) {
    const ta = h("textarea", { class: "cell", spellcheck: "false" });
    ta.value = block.code;
    const fit = () => { ta.style.height = "auto"; ta.style.height = (ta.scrollHeight + 4) + "px"; };
    ta.addEventListener("input", fit);
    ta.addEventListener("keydown", (e) => {
      if (e.key === "Tab") { e.preventDefault(); const a = ta.selectionStart; ta.value = ta.value.slice(0, a) + "    " + ta.value.slice(ta.selectionEnd); ta.selectionStart = ta.selectionEnd = a + 4; }
      if (e.key === "Enter" && (e.shiftKey || e.ctrlKey || e.metaKey)) { e.preventDefault(); run(); }
    });
    const out = h("div", { class: "cellout" });
    const runBtn = h("button", { class: "btn" }, "Run ▶");
    const resetBtn = h("button", { class: "btn ghost", title: "restore the original code" }, "Reset");
    const status = h("span", { class: "meta" });
    async function exec(code, i) {
      const r = await Engine.call({ type: "exec", step: step.id, code, reset: i === 0 });
      stepRuns[step.id] = Math.max(stepRuns[step.id] || 0, i + 1);
      return r;
    }
    async function run() {
      runBtn.disabled = true;
      try {
        await Engine.start();
        for (let j = stepRuns[step.id] || 0; j < index; j++) {           // earlier cells of this step first
          status.textContent = ` running cell ${j + 1} of this step first …`;
          const rj = await exec(cells[j].ta.value, j);
          renderCellOutput(cells[j].out, rj, true);
        }
        status.textContent = " running …";
        const r = await exec(ta.value, index);
        renderCellOutput(out, r, true);
        status.textContent = "";
      } catch (e) { status.textContent = " error: " + e.message; }
      finally { runBtn.disabled = false; }
    }
    runBtn.addEventListener("click", run);
    resetBtn.addEventListener("click", () => { ta.value = block.code; fit(); });
    renderCellOutput(out, block.recorded, false);
    const el = h("div", { class: "gcell" }, ta, h("div", { class: "gbar" }, runBtn, resetBtn, h("span", { class: "meta" }, " Shift+Enter runs"), status), out);
    setTimeout(fit, 0);
    return { el, ta, out };
  }
  function guide() {
    const box = document.getElementById("guide-box");
    const toc = h("ol", { class: "gtoc" });
    box.append(toc);
    for (const st of DATA.guide) {
      toc.append(h("li", null, h("a", { href: "#guide-" + st.id }, st.title)));
      const sec = h("div", { class: "gstep", id: "guide-" + st.id }, h("h3", null, st.title));
      const cells = [];
      for (const b of st.blocks) {
        if (b.kind === "text") { const p = richText(b.html, "p"); sec.append(p); }
        else if (b.kind === "static") {
          const pre = h("pre", { class: "code" });
          if (b.lang === "python") pre.innerHTML = hlPython(b.code); else pre.textContent = b.code;
          sec.append(pre);
        } else { const c = makeCell(st, b, cells.length, cells); cells.push(c); sec.append(c.el); }
      }
      box.append(sec);
    }
  }

  // ------------------------------------------------------------------ library viewer
  function library() {
    const box = h("div", { class: "box libview" });
    const tabs = h("div", { class: "tabs" });
    const view = h("div");
    const files = Object.keys(DATA.library);
    files.forEach((f, i) => {
      const b = h("button", null, f);
      b.addEventListener("click", () => {
        tabs.querySelectorAll("button").forEach((x) => x.classList.remove("on")); b.classList.add("on");
        view.innerHTML = ""; view.append(codeBlock(DATA.library[f]));
      });
      tabs.append(b);
      if (i === 0) setTimeout(() => b.click(), 0);
    });
    box.append(tabs, view);
    return box;
  }

  // ------------------------------------------------------------------ summary and layout
  function updateSummary() {
    const s = document.getElementById("toc-sum");
    let n = 0, ok = 0, live = 0;
    for (const c of Object.values(DATA.claims)) {
      const r = cardState[c.id] || c.recorded;
      if (!r) continue;
      n += 1; if (r.ok) ok += 1; if (cardState[c.id]) live += 1;
    }
    s.textContent = `${ok}/${n} claims pass` + (live ? ` (${live} re-run in this browser)` : " (recorded)");
  }
  async function runAll() {
    const btn = document.getElementById("run-all");
    btn.disabled = true;
    try {
      await Engine.start();
      for (const c of Object.values(DATA.claims)) {
        if (!c.live) continue;
        const card = document.getElementById("claim-" + c.id);
        await card.run();
      }
    } finally { btn.disabled = false; }
  }

  function build() {
    const main = document.getElementById("sections");
    const toc = document.getElementById("toc-links");
    let k = 0;
    for (const sec of DATA.sections) {
      k += 1;
      const sid = "sec-" + sec.id;
      toc.append(h("a", { href: "#" + sid }, `${k}. ${sec.title}`));
      const secEl = h("section", { id: sid });
      secEl.append(h("h2", null, h("span", { class: "num" }, k + "."), sec.title));
      const intro = richText(sec.intro, "p"); intro.className = "intro";
      secEl.append(intro);
      if (sec.id === "towers") secEl.append(towersPlot());
      for (const cid of sec.claims) secEl.append(makeCard(DATA.claims[cid]));
      if (sec.id === "explorer") secEl.append(explorer());
      main.append(secEl);
    }
    toc.append(h("a", { href: "#guide" }, "Guide: using the code"));
    toc.append(h("a", { href: "#library" }, "Library source"));
    guide();
    document.getElementById("library-box").append(library());
    document.getElementById("dynkin-svg").append(dynkin());
    selectNode(8);
    document.getElementById("engine-start").addEventListener("click", () => Engine.start().catch(() => {}));
    document.getElementById("engine-restart").addEventListener("click", () => Engine.restart());
    document.getElementById("run-all").addEventListener("click", runAll);
    inlineMath(document.getElementById("static-intro"));
    inlineMath(document.querySelector("#guide > p.intro"));
    updateSummary();
    // highlight the current section in the table of contents
    const links = [...toc.querySelectorAll("a")];
    const obs = new IntersectionObserver((ents) => {
      for (const e of ents) if (e.isIntersecting) links.forEach((l) => l.classList.toggle("active", l.getAttribute("href") === "#" + e.target.id));
    }, { rootMargin: "-20% 0px -70% 0px" });
    document.querySelectorAll("main section").forEach((s) => obs.observe(s));
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", build); else build();
})();
