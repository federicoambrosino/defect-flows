#!/usr/bin/env python3
"""
Read the paper's LaTeX source and .aux file and write paper/labels.json: for every label of the paper its number,
page, kind, the sections that contain it, and, for an equation, its LaTeX source.

    python paper/extract_labels.py --tex path/to/p1-phys-flows-v3.tex --aux path/to/p1-phys-flows-v3.aux

The .aux comes from compiling the paper (e.g. latexmk -pdf -outdir=/tmp/build p1-phys-flows-v3.tex). It is the
authority on which labels exist and on their numbers; the .tex supplies where they sit and what they say.
Commented-out text and the argument of \\blank{...} are ignored. labels.json is committed, so the build and the
tests do not need the paper.
"""
import argparse, datetime, hashlib, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
MATH_ENVS = {"equation", "equation*", "align", "align*", "gather", "gather*", "multline", "multline*",
             "eqnarray", "eqnarray*", "flalign", "flalign*"}
ROW_ENVS = {"align", "align*", "gather", "gather*", "eqnarray", "eqnarray*", "flalign", "flalign*"}
FLOAT_ENVS = {"figure", "figure*", "table", "table*", "subfigure", "subtable", "wrapfigure"}
SECTION_LEVEL = {"section": 1, "subsection": 2, "subsubsection": 3, "paragraph": 4}
MACRO_SKIP = re.compile(r"\\(draw|node|tikz|begin|end|textcolor|href|color|hbox|vbox|setlength|fbox|includegraphics"
                        r"|path|fill|ifmmode)\b")

# ----------------------------------------------------------------------------------------------
# reading the source
# ----------------------------------------------------------------------------------------------
def strip_comment(line):
    """drop an unescaped % and what follows it"""
    i = 0
    while True:
        j = line.find("%", i)
        if j < 0: return line
        k, n = j - 1, 0
        while k >= 0 and line[k] == "\\": n += 1; k -= 1
        if n % 2 == 0: return line[:j] + ("\n" if line.endswith("\n") else "")
        i = j + 1

def read_tex(path, seen=None):
    """the source with \\input expanded: list of (file, line number, text without comments)"""
    seen = seen or set()
    path = path if path.endswith(".tex") else path + ".tex"
    if path in seen or not os.path.exists(path): return []
    seen.add(path)
    out = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for n, raw in enumerate(f, 1):
            line = strip_comment(raw)
            line = re.sub(r"\\be(?![A-Za-z])", r"\\begin{equation}", line)      # the paper's \be ... \ee
            line = re.sub(r"\\ee(?![A-Za-z])", r"\\end{equation}", line)
            m = re.match(r"\s*\\input\{([^}]*)\}", line)
            if m and m.group(1) != "preamble":
                out += read_tex(os.path.join(os.path.dirname(path), m.group(1)), seen)
            else:
                out.append((os.path.basename(path), n, line))
    return out

def match_brace(s, i):
    """s[i] == '{': index of the matching '}'"""
    depth = 0
    while i < len(s):
        c = s[i]
        if c == "\\": i += 2; continue
        if c == "{": depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0: return i
        i += 1
    return len(s) - 1

def blank_out(text, macros=("blank", "old")):
    """replace the argument of \\blank{...} (and \\old{...}) by spaces, keeping the newlines"""
    pat = re.compile(r"\\(%s)\s*\{" % "|".join(macros))
    chars = list(text)
    pos = 0
    while True:
        m = pat.search(text, pos)
        if not m: break
        j = match_brace(text, m.end() - 1)
        for k in range(m.start(), j + 1):
            if chars[k] != "\n": chars[k] = " "
        pos = j + 1
    return "".join(chars)

# ----------------------------------------------------------------------------------------------
# the .aux file
# ----------------------------------------------------------------------------------------------
def brace_groups(s, i, n):
    """the first n {...} groups starting at s[i]"""
    out = []
    while len(out) < n and i < len(s):
        if s[i] == "{":
            j = match_brace(s, i)
            out.append(s[i + 1:j]); i = j + 1
        else:
            i += 1
    return out

def read_aux(path):
    labels = {}
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.startswith("\\newlabel{"): continue
            name, rest = brace_groups(line, len("\\newlabel"), 2)
            if name.endswith("@cref"): continue
            g = brace_groups(rest, 0, 5) + [""] * 5
            labels[name] = {"number": g[0], "page": g[1], "title": g[2], "anchor": g[3]}
    return labels

def kind_of(anchor, env):
    a = anchor.split(".")[0] if anchor else ""
    if a in SECTION_LEVEL or a == "appendix": return "section"
    if a in ("equation", "AMS"): return "equation"
    if a.startswith("table") or a == "subtable": return "table"
    if a.startswith("figure") or a == "subfigure": return "figure"
    if env in MATH_ENVS or env == "subequations": return "equation"
    if env and env.rstrip("*") in ("table", "subtable"): return "table"
    if env and env.rstrip("*") in ("figure", "subfigure", "wrapfigure"): return "figure"
    return "other"

# ----------------------------------------------------------------------------------------------
# scanning
# ----------------------------------------------------------------------------------------------
TOKEN = re.compile(r"\\(section|subsection|subsubsection|paragraph)\*?\s*(\[[^\]]*\])?\s*\{"
                   r"|\\begin\{([^}]*)\}|\\end\{([^}]*)\}|\\label\{([^}]*)\}|\\appendix\b")

def clean_math(src):
    src = re.sub(r"\\label\{[^}]*\}", "", src)
    src = re.sub(r"\\(nonumber|notag)\b", "", src)
    src = re.sub(r"[ \t]+", " ", src)
    src = re.sub(r"\n\s*\n+", "\n", src)
    return src.strip()

ROW_SEP = re.compile(r"\\\\\*?[ \t]*(?:\[[^\]\n]*\])?|\\(begin|end)\{[^}]*\}|\\.|[{}]", re.S)

def row_of(body, offset):
    """the equation of an align-like body that contains position offset: its rows up to the one that carries the number.
    A row with \\nonumber or \\notag belongs to the next numbered row, or to the last one if none follows; the
    separators inside {...} and inside an inner environment (cases, array) do not end a row"""
    depth, rows, start = 0, [], 0
    for m in ROW_SEP.finditer(body):
        t = m.group(0)
        if t.startswith("\\\\"):
            if depth == 0:
                rows.append((start, m.start())); start = m.end()
        elif t == "{" or m.group(1) == "begin": depth += 1
        elif t == "}" or m.group(1) == "end": depth -= 1
    if body[start:].strip() or not rows: rows.append((start, len(body)))
    groups, first = [], 0                        # (first row, last row) of each numbered equation
    for k, (a, b) in enumerate(rows):
        if not re.search(r"\\(nonumber|notag)\b", body[a:b]):
            groups.append((first, k)); first = k + 1
    if first < len(rows):
        if groups: groups[-1] = (groups[-1][0], len(rows) - 1)
        else: groups.append((first, len(rows) - 1))
    for i, j in groups:
        if offset <= rows[j][1]: return body[rows[i][0]:rows[j][1]]
    return body

def scan(lines):
    text = blank_out("".join(l for _, _, l in lines))
    line_starts, pos = [], 0
    for _, _, l in lines: line_starts.append(pos); pos += len(l)
    import bisect
    def where(off):
        k = bisect.bisect_right(line_starts, off) - 1
        return lines[k][0], lines[k][1]

    found = []                 # (label, offset, env stack snapshot, section stack snapshot)
    sections = []              # stack of dicts {level, title, label, offset}
    all_sections = []
    envs = []                  # stack of (name, offset of body start, offset of \begin)
    appendix = False
    for m in TOKEN.finditer(text):
        if m.group(0).startswith("\\appendix"):
            appendix = True; continue
        if m.group(1):
            level = SECTION_LEVEL[m.group(1)]
            j = match_brace(text, m.end() - 1)
            title = re.sub(r"\s+", " ", text[m.end():j]).strip()
            while sections and sections[-1]["level"] >= level: sections.pop()
            sec = {"level": level, "title": title, "label": None, "offset": m.start(), "appendix": appendix}
            sections.append(sec); all_sections.append(sec)
        elif m.group(3):
            envs.append((m.group(3), m.end(), m.start()))
        elif m.group(4):
            name = m.group(4)
            for k in range(len(envs) - 1, -1, -1):
                if envs[k][0] == name:
                    if name in MATH_ENVS or name == "subequations":
                        for f in found:
                            if f.get("open") is envs[k]:
                                body = text[envs[k][1]:m.start()]
                                if name == "subequations":                  # keep cases, pmatrix, ... inside
                                    body = re.sub(r"\\(begin|end)\{(%s)\}" % "|".join(map(re.escape, MATH_ENVS)), "", body)
                                f["src"] = clean_math(row_of(body, f["offset"] - envs[k][1])
                                                      if name in ROW_ENVS else body)
                                f["open"] = None
                    del envs[k:]
                    break
        elif m.group(5):
            math = next((e for e in reversed(envs) if e[0] in MATH_ENVS or e[0] == "subequations"), None)
            flt = next((e for e in reversed(envs) if e[0] in FLOAT_ENVS), None)
            found.append({"label": m.group(5), "offset": m.start(), "open": math,
                          "env": (math or flt or (None,))[0], "sections": list(sections), "src": None})
    return found, all_sections, where

# ----------------------------------------------------------------------------------------------
# macros for KaTeX
# ----------------------------------------------------------------------------------------------
NEWCMD = re.compile(r"\\(?:re)?newcommand\*?\s*\{?\\([A-Za-z]+)\}?\s*(?:\[(\d)\])?\s*\{")

def katex_macros(paths):
    macros = {}
    for p in paths:
        if not os.path.exists(p): continue
        text = "".join(strip_comment(l) for l in open(p, encoding="utf-8", errors="replace"))
        for m in NEWCMD.finditer(text):
            j = match_brace(text, m.end() - 1)
            body = text[m.end():j].strip()
            if "\n" in body or MACRO_SKIP.search(body) or not body: continue
            macros["\\" + m.group(1)] = body
    return macros

# ----------------------------------------------------------------------------------------------
def git_info(path):
    d = os.path.dirname(os.path.abspath(path))
    try:
        h = subprocess.run(["git", "-C", d, "log", "-1", "--format=%H %cI %an"], capture_output=True, text=True,
                           check=True).stdout.split(" ", 2)
        dirty = subprocess.run(["git", "-C", d, "status", "--porcelain", "--", os.path.basename(path)],
                               capture_output=True, text=True).stdout.strip() != ""
        return {"commit": h[0], "date": h[1], "author": h[2].strip(), "uncommitted_changes": dirty}
    except Exception:
        return {}

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tex", required=True, help="main .tex file of the paper")
    ap.add_argument("--aux", required=True, help=".aux file from compiling it")
    ap.add_argument("--out", default=os.path.join(HERE, "labels.json"))
    args = ap.parse_args()

    aux = read_aux(args.aux)
    lines = read_tex(args.tex)
    found, all_sections, where = scan(lines)

    # attach section labels: a label whose aux anchor is a sectioning anchor names the section it follows
    for f in found:
        a = aux.get(f["label"], {})
        if kind_of(a.get("anchor", ""), f["env"]) == "section" and f["sections"]:
            sec = f["sections"][-1]
            if sec["label"] is None: sec["label"] = f["label"]

    labels, duplicates = {}, []
    for f in found:
        name = f["label"]
        if name not in aux: continue                       # not compiled (e.g. an unused figure), skip
        a = aux[name]
        kind = kind_of(a["anchor"], f["env"])
        chain = [s for s in f["sections"] if not (kind == "section" and s["label"] == name)]
        fil, ln = where(f["offset"])
        entry = {"number": a["number"], "page": a["page"], "kind": kind, "env": f["env"], "file": fil, "line": ln,
                 "sections": [s["label"] for s in chain if s["label"]],
                 "section_titles": [s["title"] for s in chain], "appendix": bool(chain and chain[0]["appendix"])}
        if kind == "section":
            entry["title"] = next((s["title"] for s in f["sections"] if s["label"] == name), a["title"])
        elif kind == "equation" and f["src"]:
            entry["tex"] = f["src"]
        elif kind in ("table", "figure"):
            entry["caption"] = re.sub(r"\s+", " ", a["title"]).strip()
        if name in labels:
            duplicates.append(name); continue
        labels[name] = entry

    d = os.path.dirname(os.path.abspath(args.tex))
    with open(args.tex, "rb") as source:
        digest = hashlib.sha256(source.read()).hexdigest()
    out = {"paper": {"file": os.path.basename(args.tex), "sha256": digest, **git_info(args.tex),
                     "generated": datetime.datetime.now().astimezone().isoformat(timespec="seconds")},
           "katex_macros": katex_macros([os.path.join(d, "preamble.tex"), args.tex]),
           "sections": [{"label": s["label"], "title": s["title"], "level": s["level"],
                         "number": aux.get(s["label"], {}).get("number") if s["label"] else None}
                        for s in all_sections],
           "labels": labels}
    with open(args.out, "w") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    missing = sorted(set(aux) - set(labels) - {f["label"] for f in found})
    print(f"{len(labels)} labels written to {os.path.relpath(args.out)}"
          f"{'; duplicates in the source: ' + ', '.join(sorted(set(duplicates))) if duplicates else ''}")
    missing = [x for x in missing if not x.startswith("sub@")]
    if missing: print(f"in the .aux but not found in the source: {', '.join(missing[:20])}", file=sys.stderr)

if __name__ == "__main__":
    main()
