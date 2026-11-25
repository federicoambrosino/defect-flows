/* Python engine for the page: Pyodide (CPython compiled to WebAssembly) running in a module Web Worker,
   with numpy (Pyodide distribution) and python-flint (WebAssembly wheel from PyPI).
   Messages in:  {type:"init", cfg, sources}, {type:"run", id, claim}, {type:"explore", id, a, b, delta}
   Messages out: {type:"status", text}, {type:"ready", env}, {type:"stdout", id, text},
                 {type:"result", id, json}, {type:"error", id, message} */
let py = null, runner = null, current = null;

function post(m) { self.postMessage(m); }

async function init(cfg, sources) {
  post({ type: "status", text: "downloading Pyodide …" });
  const mod = await import(cfg.pyodide_url + "pyodide.mjs");
  py = await mod.loadPyodide({ indexURL: cfg.pyodide_url });
  py.setStdout({ batched: (s) => post({ type: "stdout", id: current, text: s }) });
  py.setStderr({ batched: (s) => post({ type: "stdout", id: current, text: s }) });
  post({ type: "status", text: "loading numpy …" });
  await py.loadPackage(["numpy", "micropip"]);
  post({ type: "status", text: "installing python-flint …" });
  const micropip = py.pyimport("micropip");
  let installed = false, lastErr = null;
  for (const spec of cfg.flint) {
    try { await micropip.install(spec); installed = true; break; }
    catch (e) { lastErr = e; }
  }
  if (!installed) throw new Error("could not install python-flint: " + lastErr);
  post({ type: "status", text: "loading " + cfg.package + " …" });
  for (const [path, code] of Object.entries(sources)) {
    const full = "/home/pyodide/" + path;
    py.FS.mkdirTree(full.substring(0, full.lastIndexOf("/")));
    py.FS.writeFile(full, code);
  }
  py.runPython("import sys; sys.path.insert(0, '/home/pyodide')\nfrom " + cfg.package + " import runner");
  runner = py.globals.get("runner");
  const env = JSON.parse(py.runPython("import json; json.dumps(runner.environment())"));
  env.pyodide = py.version;
  post({ type: "ready", env });
}

self.onmessage = async (ev) => {
  const m = ev.data;
  try {
    if (m.type === "init") { await init(m.cfg, m.sources); return; }
    current = m.id;
    if (m.type === "run") {
      const json = runner.run_claim_json(m.claim);
      post({ type: "result", id: m.id, json });
    } else if (m.type === "exec") {
      const json = runner.exec_cell_json(m.step, m.code, m.reset ? true : false);
      post({ type: "result", id: m.id, json });
    } else if (m.type === "explore") {
      const json = (m.delta === null || m.delta === undefined) ? runner.explore_json(m.a, m.b)
                                                               : runner.explore_json(m.a, m.b, m.delta);
      post({ type: "result", id: m.id, json });
    }
  } catch (e) {
    post({ type: "error", id: m.id === undefined ? null : m.id, message: String(e && e.message ? e.message : e) });
  } finally {
    current = null;
  }
};
