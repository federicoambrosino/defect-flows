"""
guidefile.py -- parse guide/guide.md into steps of text, runnable cells and static code.

Format: '## Title' starts a step; paragraphs are text (inline $LaTeX$, `code`, **bold**);
```python blocks are runnable cells; ```bash and ```python norun blocks are shown, not run.
"""
import html, re

def _inline(t):
    t = html.escape(t, quote=False)
    t = re.sub(r"`([^`]+)`", r"<code>\1</code>", t)
    t = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", t)
    return t

def parse(path):
    steps, cur, buf, code, lang = [], None, [], None, None
    def flush():
        if buf and cur is not None:
            text = " ".join(l.strip() for l in buf).strip()
            if text: cur["blocks"].append({"kind": "text", "html": _inline(text)})
        buf.clear()
    for line in open(path, encoding="utf-8").read().splitlines():
        if code is not None:
            if line.strip() == "```":
                kind = "cell" if lang == "python" else "static"
                cur["blocks"].append({"kind": kind, "code": "\n".join(code).rstrip() + "\n", "lang": lang.split()[0]})
                code, lang = None, None
            else:
                code.append(line)
            continue
        if line.startswith("## "):
            flush()
            cur = {"id": f"g{len(steps) + 1}", "title": line[3:].strip(), "blocks": []}
            steps.append(cur)
        elif line.startswith("```"):
            flush()
            code, lang = [], (line[3:].strip() or "text")
        elif not line.strip():
            flush()
        else:
            buf.append(line)
    flush()
    return steps
