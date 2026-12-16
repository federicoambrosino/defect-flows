/* Interactive companion pages (one per model: E8, E7): renders the claims recorded by build_site.py and re-runs
   them in the browser through a Pyodide worker.  Everything model-specific comes in DATA. */
(function () {
  "use strict";
  const DATA = JSON.parse(document.getElementById("page-data").textContent);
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
  // ------------------------------------------------------------------ paper references
  // \eqref{label} and \ref{label} in any text are shown as the paper's numbers, linked to the paper -> code page
  const PAPER = DATA.paper || { numbers: {}, index: "../paper/index.html", macros: {} };
  const REF = /\\(eqref|ref)\{([^}]*)\}/g;
  function refShown(kind, lab) {
    const n = PAPER.numbers[lab];
    return n ? (kind === "eqref" ? `(${n})` : n) : `[${lab}?]`;
  }
  function paperHref(lab) { return PAPER.index + "#" + encodeURIComponent(lab); }
  function refsMath(s) { return String(s).replace(REF, (_, k, l) => `\\text{${refShown(k, l)}}`); }
  function refsHTML(s) {
    let inside = false;
    return String(s).split(/(?<!\\)(\$)/).map((p) => {
      if (p === "$") { inside = !inside; return p; }
      return p.replace(REF, (_, k, l) => inside ? `\\text{${refShown(k, l)}}` : `<a class="pref" href="${paperHref(l)}">${refShown(k, l)}</a>`);
    }).join("");
  }
  function citeLabel(p) {
    if (p.kind === "table") return "Table " + p.number;
    if (p.kind === "figure") return "Fig. " + p.number;
    if (p.kind === "section") return "§" + p.number;
    return p.number ? `(${p.number})` : p.label + "?";
  }

  function tex(latex, display, macros) {
    const span = h(display ? "div" : "span");
    latex = refsMath(latex);
    if (window.katex) {
      try { katex.render(latex, span, { displayMode: !!display, throwOnError: false, strict: "ignore", macros: macros || {} }); return span; }
      catch (e) { /* fall through */ }
    }
    span.textContent = latex;
    return span;
  }
  function inlineMath(node) {
    if (node.innerHTML.includes("ref{")) node.innerHTML = refsHTML(node.innerHTML);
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
      } else if (it.kind === "math" && it.collapsed) {     // long formulas: closed until clicked, typeset on first open
        const d = h("details", { class: "it-math long" });
        const s = h("summary"); s.append(richText(it.caption || "formula", "span")); d.append(s);
        d.addEventListener("toggle", () => { if (d.open && !d.dataset.done) { d.append(tex(it.latex, true)); d.dataset.done = "1"; } });
        box.append(d);
      } else if (it.kind === "math") {
        const d = h("div", { class: "it-math" + (it.scroll ? " scroll" : "") });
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
      } else if (it.kind === "html") {             // figures drawn by the page's own Python (SVG)
        const d = h("div", { class: "it-html" });
        if (it.caption) { const c = richText(it.caption, "div"); c.className = "cap"; d.append(c); }
        const f = h("div"); f.innerHTML = it.html; if (it.html.includes("$")) inlineMath(f); d.append(f);
        box.append(d);
      } else if (it.kind === "rep") {
        const d = h("div", { class: "rep" });
        const rt = richText(it.title + `  <span style="font-weight:400;color:var(--muted)">dimension vector (${it.dims.join(", ")})</span>`, "div");
        rt.className = "rt"; d.append(rt);
        if (it.note) d.append(richText(it.note, "div"));
        const g = h("div", { class: "grid" });
        for (const [k, v] of Object.entries(it.arrows)) g.append(h("div", { class: "mat" }, tex(k + " = " + v, true)));
        if (it.large) g.append(h("div", { class: "det" }, DATA.meta.large_note));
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
      const cfg = { pyodide_url: abs(CFG.pyodide_url), package: CFG.package, flint: CFG.flint.map((x) => /\.whl$/.test(x) ? abs(x) : x) };
      this.ready = new Promise((resolve, reject) => {
        this.worker.onmessage = (ev) => {
          const m = ev.data;
          if (m.type === "status") this.setStatus("loading", m.text);
          else if (m.type === "ready") {
            this.env = m.env;
            this.setStatus("ready", `ready · Pyodide ${m.env.pyodide} · python-flint ${m.env.python_flint} · ${m.env.modulus_bits ? m.env.modulus_bits + "-bit primes" : "exact arithmetic"}`);
            resolve();
          } else if (m.type === "stdout") { const p = this.pending[m.id]; if (p && p.onStdout) p.onStdout(m.text); }
          else if (m.type === "result") { const p = this.pending[m.id]; delete this.pending[m.id]; if (p) p.resolve(JSON.parse(m.json)); }
          else if (m.type === "error") {
            if (m.id === null || m.id === undefined) { console.error(m.message); this.setStatus("error", "error: " + m.message.split("\n").filter(Boolean).slice(-1)[0].slice(0, 200)); reject(new Error(m.message)); }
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
    const runBtn = h("button", { class: "btn run", "data-live": c.live ? "1" : "0", title: c.live ? "re-run this check in your browser" : "too heavy for the browser: " + DATA.meta.run_cmd + (c.cost === "heavy" ? " --node4" : "") }, c.live ? "Run ▶" : "native only");
    if (!c.live) runBtn.disabled = true;
    const badge = h("span", null, statusBadge("idle", rec ? rec.ok : undefined, rec ? rec.elapsed : undefined, false));
    const cites = (c.paper || []).map((p) => h("a", { class: "paper", href: paperHref(p.label),
      title: (p.where ? p.where.replace(/\$/g, "") + " · " : "") + "label " + p.label + " · the paper → code page lists every check of it" }, citeLabel(p)));
    const head = h("div", { class: "head" }, h("span", { class: "cid" }, c.id), inlineMath(h("span", { class: "title", html: c.title })),
      cites.length ? h("span", { class: "cites" }, cites) : h("span", { class: "paper beyond", title: "this check cites no equation of the paper" }, "beyond the paper"),
      h("span", {class: "paper beyond"}, c.evidence), badge, runBtn);
    const statement = h("div", { class: "statement" }, tex(c.statement, true));
    const primary = (c.paper || []).find((p) => p.tex || p.caption);
    let inPaper = null;
    if (primary) {
      const body = h("div", { class: "body" });
      if (primary.tex) body.append(tex(primary.tex, true, PAPER.macros));
      else body.append(richText(primary.caption, "div"));
      inPaper = h("details", { class: "inpaper", open: "" },
        h("summary", null, "In the paper ", h("a", { href: paperHref(primary.label) }, citeLabel(primary)),
          primary.where ? inlineMath(h("span", { class: "src", html: primary.where })) : null), body);
    }
    const how = c.how ? richText(c.how, "div") : null;
    if (how) how.className = "how";
    const outBody = h("div", { class: "body" });
    const consoleBox = h("div", { class: "console", style: "display:none" });
    const meta = h("div", { class: "meta" });
    function showResult(res, live) {
      outBody.innerHTML = "";
      outBody.append(renderItems(res.items));
      if (!live) {
        const stamp = res.provenance || {};
        const digest = stamp.source_sha256;
        meta.textContent = ["recorded " + (stamp.date || "date unavailable"),
          nChecks(res.items) + " checks", digest ? "SHA-256 " + digest.slice(0, 12) : "source unverified"].join(" · ");
        meta.title = digest || "";
      }
      else if (live) meta.textContent = `run in your browser · ${nChecks(res.items)} checks · ${fmtTime(res.elapsed)}`;
      outBody.append(meta, consoleBox);
    }
    if (rec) showResult(rec, false);
    else outBody.append(h("div", { class: "meta" }, c.live ? "not recorded yet: press Run" : "not recorded: run " + DATA.meta.run_cmd + (c.cost === "heavy" ? " --node4" : "") + " --record"));
    const outDet = h("details", { open: "" }, h("summary", null, "Output"), outBody);
    const codeDet = h("details", null, h("summary", null, "Python code", h("span", { class: "src" }, c.module)), h("div", { class: "body" }, codeBlock(c.source)));
    const card = h("div", { class: "card", id: "claim-" + c.id }, head, inPaper, statement, how, outDet, codeDet);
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
  const POS = DATA.dynkin ? DATA.dynkin.pos : {};
  const EDGES = DATA.dynkin ? DATA.dynkin.edges : [];
  const SUB = "₀₁₂₃₄₅₆₇₈₉";
  function dynkin() {
    const NS = "http://www.w3.org/2000/svg";
    const svg = document.createElementNS(NS, "svg");
    svg.setAttribute("viewBox", "0 0 720 215");
    const mk = (tag, attrs, text) => { const e = document.createElementNS(NS, tag); for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v); if (text !== undefined) e.textContent = text; return e; };
    for (const [a, b] of EDGES) svg.append(mk("line", { x1: POS[a][0], y1: POS[a][1], x2: POS[b][0], y2: POS[b][1], stroke: "#9aa3b2", "stroke-width": 2 }));
    const D = DATA.dynkin, up = D.up || 2, kink = D.kink || 4;   // node `up` sits above node `kink`, as in the paper's figure
    for (const a of D.nodes) {
      const n = DATA.nodes[a];
      const g = mk("g", { class: "node", "data-node": a, transform: `translate(${POS[a][0]},${POS[a][1]})` });
      const odd = (D.odd || []).includes(a), hl = (D.shaded || []).includes(a);
      if (odd) g.append(mk("circle", { r: 24, class: "ring" }));
      g.append(mk("circle", { r: 19, class: [odd ? "odd" : "", hl ? "hl" : ""].join(" ").trim() }));
      g.append(mk("text", { class: "lab", "text-anchor": "middle", dy: 6, "font-size": 18, "font-weight": 600, fill: "#1f4e8c" }, String(a)));
      const m = "m" + SUB[n.mass_index];
      const side = (anchor, x, y, size, fill, text, cls) => g.append(mk("text", Object.assign({ "text-anchor": anchor, x, y, "font-size": size, fill }, cls ? { class: cls } : {}), text));
      if (a === up) {                     // mass to the right, content to the left
        side("start", 30, 6, 17, "#1f2328", m);
        side("end", -30, 5, 14, "#5d6470", n.content_text, "halo");
      } else {
        if (a === kink) side("start", 16, -24, 17, "#1f2328", m);   // above right, clear of the vertical edge
        else side("middle", 0, odd ? -32 : -29, 17, "#1f2328", m);
        side("middle", 0, odd ? 46 : 42, 14, "#5d6470", n.content_text, "halo");
      }
      g.addEventListener("click", () => selectNode(a));
      svg.append(g);
    }
    (D.note || []).forEach((line, i) => svg.append(mk("text", { x: D.note_x || 420, y: (D.note_y || 30) + 22 * i, "font-size": 15, fill: "#5d6470" }, line)));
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
    for (const [k, v, disp] of n.rows) row(k, disp === null ? v : tex(v, disp));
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
    const order = DATA.dynkin.order || DATA.dynkin.nodes;
    for (const a of order) { opt(selA, a, `${a}  (${DATA.nodes[a].content_text})`); opt(selB, a, `${a}  (${DATA.nodes[a].content_text})`); }
    opt(selD, "scan", "all Δ (scan)");
    for (let d = 0; d < 32; d++) opt(selD, d, String(d));
    selA.value = String(order[0]); selB.value = String(order[1]);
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
  function loadScript(url) {
    return new Promise((resolve, reject) => {
      const s = h("script", { src: url });
      s.onload = () => (window.Plotly ? resolve(window.Plotly) : reject(new Error("no Plotly in " + url)));
      s.onerror = () => { s.remove(); reject(new Error("could not load " + url)); };
      document.head.append(s);
    });
  }
  function loadPlotly() {
    if (window.Plotly) return Promise.resolve(window.Plotly);
    if (!plotlyPromise) {
      const urls = CFG.plotly_urls || [CFG.plotly_url];           // CDN mirrors, tried in order
      plotlyPromise = urls.reduce((p, url) => p.catch(() => loadScript(url)), Promise.reject(new Error("start")))
        .catch(() => { plotlyPromise = null; throw new Error("could not load plotly.js (tried " + urls.join(", ") + ")"); });
    }
    return plotlyPromise;
  }
  const TW_PALETTE = ["#ff8a00", "#2fc52f", "#a04fd0", "#00a6a6", "#f07878"];
  const TW_BLUE = "#1c2fd8", TW_RED = "#e3241b";
  function* towerRows(v, nsect) {
    // v.towers, or the compact form of build_site.pack_towers (rows; pairs: each also drawn as its mirror image)
    if (v.towers) { yield* v.towers; return; }
    const D = v.rows ? v : window.TOWER_DATA[v.key];
    for (const [groups, twice] of [[D.rows, false], [D.pairs, true]])
      for (const [n0, n1, kind, x] of groups) {
        const [col, dash] = D.kinds[kind];
        for (let i = 0; i < x.length; i += 3) {
          const re = x[i] / 1e4, im = x[i + 1] / 1e4, note = D.notes[x[i + 2]];
          yield [re, im, n0, n1, note, col, dash];
          if (twice) {
            const [a, b] = v.mirror;                            // (a + ib)(re - i im), sectors n -> nsect-1-n
            yield [a * re + b * im, b * re - a * im, nsect - 1 - n1, nsect - 1 - n0, note, col, dash];
          }
        }
      }
  }
  const towerLoads = {};
  function loadTowers(v) {
    // the larger plots live in their own files (v.src), loaded when selected
    if (!v.src || (window.TOWER_DATA && window.TOWER_DATA[v.key])) return Promise.resolve();
    if (!towerLoads[v.key]) towerLoads[v.key] = new Promise((resolve, reject) => {
      const s = h("script", { src: v.src });
      s.onload = () => (window.TOWER_DATA && window.TOWER_DATA[v.key] ? resolve() : reject(new Error("no data in " + v.src)));
      s.onerror = () => { s.remove(); delete towerLoads[v.key]; reject(new Error("could not load " + v.src)); };
      document.head.append(s);
    });
    return towerLoads[v.key];
  }
  function towerTraces(v, T) {
    // rows: [Re, Im of b f/f_k, first sector, last sector, note, colour, dash]; colour is -2 blue, -1 red, k coloured,
    // null grey, or an explicit style [css colour, width, name]
    const nsect = v.nsect || T.nsect, step = Math.PI * T.theta_max / nsect, alpha = v.alpha || T.alpha;   // per variant where the models differ
    const many = v.count || 0, PER = many > 20000 ? 3 : many > 2000 ? 6 : 24;             // points per sector of one arc
    const TW_GREY = many > 20000 ? "rgb(190,190,190)" : many > 2000 ? "rgb(160,160,160)" : "rgba(70,70,70,0.8)", thin = many > 2000 ? 1 : 2;
    const fmt = (x) => (x < 0 ? "−" : "") + Math.abs(x).toFixed(4);
    const groups = {};
    for (const [re, im, n0, n1, note, col, dash] of towerRows(v, nsect)) {
      const explicit = Array.isArray(col);
      const ck = explicit ? "x:" + col.join(":") : col === -2 ? "blue" : col === -1 ? "red" : col === null ? "grey" : "c" + (col % TW_PALETTE.length);
      const key = ck + "|" + (dash || "solid");
      const g = groups[key] || (groups[key] = { ck, explicit: explicit ? col : null, dash: dash || "solid", x: [], y: [], z: [], text: [] });
      const label = `${v.value_label || "b"} = ${fmt(re)}${im < 0 ? "−" : "+"}${Math.abs(im).toFixed(4)}i,  ` +
        `window χ<sub>${n0},${n1 + 1}</sub>` + (note ? `,  ${note}` : "");
      const npt = PER * (n1 - n0 + 1);
      for (let j = 0; j <= npt; j++) {
        const th = (n0 + j / PER) * step, ca = Math.cos(alpha * th), sa = Math.sin(alpha * th);
        g.x.push(th / Math.PI); g.y.push(-(re * sa + im * ca)); g.z.push(-(re * ca - im * sa)); g.text.push(label);
      }
      g.x.push(null); g.y.push(null); g.z.push(null); g.text.push("");
    }
    // style: [colour, width, legend entry, legend rank]; explicit styles come from the data
    const style = { blue: [TW_BLUE, 7, "b = f<sub>k</sub>/f: leading", 1], red: [TW_RED, 7, "b = ω<sup>28</sup> f<sub>k</sub>/f", 2],
                    grey: [TW_GREY, thin, "other sub-leading", 9] };
    TW_PALETTE.forEach((c, k) => { style["c" + k] = [c, 5, "least suppressed sub-leading", 5]; });
    for (const g of Object.values(groups)) if (g.explicit) style[g.ck] = g.explicit;
    const draw = (g) => (g.explicit ? g.explicit[1] : g.ck === "grey" ? 0 : g.ck === "blue" ? 8 : g.ck === "red" ? 9 : 1 + +g.ck.slice(1));
    const seen = new Set();
    return Object.values(groups).sort((a, b) => draw(a) - draw(b)).map((g) => {
      const st = style[g.ck], grp = st[2];
      const first = !seen.has(grp); seen.add(grp);
      return {
      type: "scatter3d", mode: "lines", name: st[2], legendgroup: grp, showlegend: first, legendrank: st[3] || 5,
      x: g.x, y: g.y, z: g.z, text: g.text,
      line: { color: st[0], width: st[1], dash: g.dash },
      hovertemplate: "θ/π=%{x:.3f}<br>Im ℰ=%{y:.3f}<br>Re ℰ=%{z:.3f}<br>%{text}<extra></extra>" };
    });
  }
  function drawTowers(div, status) {
    const T = DATA.towers;
    const ax = { backgroundcolor: "white", gridcolor: "#DFE8F3", gridwidth: 2, linecolor: "#EBF0F8", showbackground: true, zerolinecolor: "#EBF0F8" };
    const cam = (type, eye, up) => ({ "scene.camera.projection.type": type, "scene.camera.eye": eye, "scene.camera.up": up });
    const layout = {
      title: { text: T.variants[0].title, font: { size: 15 }, x: 0.5, y: 0.985, yanchor: "top" },
      height: 880, margin: { l: 10, r: 10, t: 140, b: 110 }, paper_bgcolor: "white", hoverlabel: { align: "left" },
      scene: {
        xaxis: Object.assign({ title: { text: "θ/π" }, range: [0, T.theta_max] }, ax),
        yaxis: Object.assign({ title: { text: "Im ℰ" }, range: [-1.1, 1.1] }, ax),
        zaxis: Object.assign({ title: { text: "Re ℰ" } }, ax),
        aspectmode: "manual", aspectratio: { x: 2.4, y: 0.9, z: 1.25 },
        camera: { eye: { x: 1.7, y: -2.2, z: 1.05 }, up: { x: 0, y: 0, z: 1 } },
      },
      updatemenus: [
        { active: 0, direction: "down", showactive: true, x: 0, xanchor: "left", y: 1.13, yanchor: "top",
          buttons: T.variants.map((v) => ({ method: "skip", label: v.label })) },
        { type: "buttons", direction: "right", showactive: true, x: T.buttons_x || 0.2, xanchor: "left", y: 1.13, yanchor: "top",
          buttons: [
            { method: "relayout", label: "3d", args: [cam("perspective", { x: 1.7, y: -2.2, z: 1.05 }, { x: 0, y: 0, z: 1 })] },
            { method: "relayout", label: "eye: (θ, Im ℰ)", args: [cam("orthographic", { x: 0.001, y: 0.001, z: 2 }, { x: 0, y: 1, z: 0 })] },
            { method: "relayout", label: "suppression: (θ, Re ℰ)", args: [cam("orthographic", { x: 0.001, y: -2, z: 0.001 }, { x: 0, y: 0, z: 1 })] },
            { method: "relayout", label: "end-on: (Re ℰ, Im ℰ)", args: [cam("orthographic", { x: -2, y: 0.001, z: 0.001 }, { x: 0, y: 1, z: 0 })] },
          ] },
      ],
      modebar: { orientation: "v" },
      showlegend: true,
      legend: { title: { text: T.legend_title || "", side: "top left" }, orientation: "h", x: 0, xanchor: "left",
                entrywidth: 0.33, entrywidthmode: "fraction",
                y: 0, yanchor: "top",
                bgcolor: "rgba(255,255,255,0.88)", bordercolor: "#d9d6ce", borderwidth: 1, font: { size: 12 },
                itemclick: "toggle", itemdoubleclick: "toggleothers" },
      annotations: [{ text: T.annotation, align: "left",
        x: 0, xanchor: "left", xref: "paper", y: 1.04, yref: "paper", showarrow: false, font: { color: "#555", size: 11 } }],
    };
    const config = { displaylogo: false, toImageButtonOptions: { format: "png", scale: 2 }, responsive: true };
    let shown = 0, wanted = 0;
    const select = (i) => {
      const v = T.variants[i]; wanted = i;
      status.textContent = v.src ? `loading the ${v.count.toLocaleString("en")} towers of ${v.label} …` : "";
      return loadTowers(v).then(() => new Promise((r) => setTimeout(r, 30))).then(() => {     // let the message appear
        if (wanted !== i) return undefined;                                                    // another one was chosen meanwhile
        const now = div.layout;                                                                // keep the view
        layout.scene.camera = now.scene.camera;
        layout.updatemenus = [Object.assign({}, layout.updatemenus[0], { active: i }),
                              Object.assign({}, layout.updatemenus[1], { active: now.updatemenus[1].active })];
        layout.title = Object.assign({}, layout.title, { text: v.title });
        return Plotly.react(div, towerTraces(v, T), Object.assign({}, layout), config).then(() => { shown = i; status.textContent = ""; });
      }).catch((e) => {
        status.textContent = `${v.label} could not be shown: ${e && e.message ? e.message : e}.`;
        return Plotly.relayout(div, { "updatemenus[0].active": shown });
      });
    };
    return Plotly.newPlot(div, towerTraces(T.variants[0], T), layout, config).then(() => {
      div.on("plotly_buttonclicked", (e) => { if (e.menu._index === 0) select(e.active); });
    });
  }
  function towersPlot() {
    const T = DATA.towers;
    const box = h("div", { class: "box towers" });
    box.append(h("h3", null, "3d plot"));
    for (const p of T.box_html) box.append(richText(p, "p"));
    if (T.summary) box.append(h("div", { class: "meta" }, T.summary));
    const status = h("div", { class: "meta towers-status" });
    const plot = h("div", { class: "towers-plot" });
    box.append(status, plot);
    let started = false;
    const waiting = (msg) => {
      plot.innerHTML = "";
      const btn = h("button", { class: "btn" }, "Show the 3d plot");
      btn.addEventListener("click", go);
      plot.append(h("div", { class: "meta" }, msg, "  ", btn));
    };
    function go() {
      if (started) return; started = true;
      waiting("loading plotly.js …");
      loadPlotly()
        .then(() => { plot.innerHTML = ""; return drawTowers(plot, status); })
        .catch((e) => { started = false; waiting("The 3d plot could not be drawn: " + (e && e.message ? e.message : e) + "."); });
    }
    waiting("The 3d plot is drawn with plotly.js, loaded from a CDN when this section comes into view.");
    // start when the box comes near the viewport; observe only once the box is in the document (some browsers
    // never report targets observed while detached), and start anyway after a few seconds as a fallback
    const arm = () => {
      if (!box.isConnected) { setTimeout(arm, 50); return; }
      if ("IntersectionObserver" in window) {
        const obs = new IntersectionObserver((ents) => { if (ents.some((e) => e.isIntersecting)) { obs.disconnect(); go(); } },
          { rootMargin: "800px 0px" });
        obs.observe(box);
      }
      setTimeout(go, 4000);
    };
    setTimeout(arm, 0);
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
      if (sec.id === "towers" && DATA.towers && !DATA.towers.after) secEl.append(towersPlot());
      for (const cid of sec.claims) {
        secEl.append(makeCard(DATA.claims[cid]));
        if (DATA.towers && DATA.towers.after === cid) secEl.append(towersPlot());   // pages that place the 3d plot after a claim
      }
      if (sec.id === "explorer") secEl.append(explorer());
      main.append(secEl);
    }
    if (DATA.guide && DATA.guide.length) toc.append(h("a", { href: "#guide" }, "Guide: using the code"));
    toc.append(h("a", { href: "#library" }, "Library source"));
    if (DATA.guide && DATA.guide.length) guide();
    document.getElementById("library-box").append(library());
    if (DATA.dynkin) { document.getElementById("dynkin-svg").append(dynkin()); selectNode(DATA.dynkin.first); }
    else document.querySelector(".dynkin").style.display = "none";
    if (!DATA.guide || !DATA.guide.length) document.getElementById("guide").style.display = "none";
    document.getElementById("engine-start").addEventListener("click", () => Engine.start().catch(() => {}));
    document.getElementById("engine-restart").addEventListener("click", () => Engine.restart());
    document.getElementById("run-all").addEventListener("click", runAll);
    inlineMath(document.getElementById("static-intro"));
    const gi = document.querySelector("#guide > p.intro"); if (gi) inlineMath(gi);
    updateSummary();
    // highlight the current section in the table of contents
    const links = [...toc.querySelectorAll("a")];
    const obs = new IntersectionObserver((ents) => {
      for (const e of ents) if (e.isIntersecting) links.forEach((l) => l.classList.toggle("active", l.getAttribute("href") === "#" + e.target.id));
    }, { rootMargin: "-20% 0px -70% 0px" });
    document.querySelectorAll("main section").forEach((s) => obs.observe(s));
    // deep links from the paper -> code page: #claim-<id>
    if (location.hash.startsWith("#claim-")) {
      const el = document.getElementById(decodeURIComponent(location.hash.slice(1)));
      if (el) { el.scrollIntoView(); flash(el.id.slice(6)); }
    }
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", build); else build();
})();
