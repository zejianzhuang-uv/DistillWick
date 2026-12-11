# Publication-size quark-line diagrams (single-column width, 8.6 cm) of
# pi N -> pi N and pi N <-> Delta from DistillWick output.
# Input lines: <number of Wick terms> <flavor>:<qbar hadron>><q hadron> ...
# Hadron names end in 1 (sink t1, drawn left) or 0 (source t0, drawn right).
import sys
from collections import Counter

def read(path):
    graphs = []
    for line in open(path):
        w = line.split()
        if w:
            graphs.append((int(w[0]), [tuple([e.split(":")[0]] + e.split(":")[1].split(">")) for e in w[1:]]))
    return graphs

PREAMBLE = r"""\documentclass[border=1pt]{standalone}
\usepackage{amsmath}
\usepackage{xcolor}
\usepackage{tikz}
\usetikzlibrary{arrows.meta}
\definecolor{cfwd}{RGB}{31,94,184}
\definecolor{cbwd}{RGB}{200,55,45}
\definecolor{csame}{RGB}{38,140,76}
\definecolor{cnuc}{RGB}{243,156,18}
\definecolor{cpion}{RGB}{142,68,173}
\definecolor{cdelta}{RGB}{22,140,120}
\tikzset{had/.style={circle, line width=0.5pt, minimum size=4.2mm, inner sep=0pt, font=\scriptsize},
         nuc/.style={had, draw=cnuc!80!black, fill=cnuc!25},
         pion/.style={had, draw=cpion!80!black, fill=cpion!15},
         delta/.style={had, draw=cdelta!80!black, fill=cdelta!20},
         fwd/.style={->, line width=0.7pt, cfwd},
         bwd/.style={->, line width=0.7pt, cbwd},
         same/.style={->, line width=0.7pt, csame, densely dashed},
         band/.style={rounded corners=1.5pt}}
\begin{document}
"""

def node_style(name):
    return {"N": "nuc", "P": "pion", "D": "delta"}[name[0]]

def node_label(name):
    return {"N": "N", "P": r"\pi", "D": r"\Delta"}[name[0]]

def line_style(a, b):
    if a[-1] == "0" and b[-1] == "1":
        return "fwd"
    if a[-1] == "1" and b[-1] == "0":
        return "bwd"
    return "same"

def diagram(edges, hadrons, letter, mult):
    # hadrons: list of names; baryon on top, pion below, sink x = 0, source x = W
    W, H = 1.3, 0.8
    pos = {}
    for name in hadrons:
        x = 0 if name[-1] == "1" else W
        y = H if name[0] in "ND" else 0
        pos[name] = (x, y)
    s = [r"\begin{tikzpicture}[>={Stealth[length=1.1mm]}]"]
    s.append(r"\fill[band, cfwd!6] (-0.3,-0.3) rectangle (0.3,%.2f);" % (H + 0.3))
    s.append(r"\fill[band, cbwd!6] (%.2f,-0.3) rectangle (%.2f,%.2f);" % (W - 0.3, W + 0.3, H + 0.3))
    for name, (x, y) in pos.items():
        s.append(r"\node[%s] (%s) at (%.2f,%.2f) {$%s$};" % (node_style(name), name, x, y, node_label(name)))
    seen = Counter()
    for flavor, a, b in edges:
        key = tuple(sorted((a, b)))
        k = seen[key]
        seen[key] += 1
        n_par = sum(1 for _, x, y in edges if tuple(sorted((x, y))) == key)
        bend = (k - (n_par - 1) / 2) * 22
        if (a, b) != key:          # bend left is relative to the direction of the line
            bend = -bend
        if a[-1] == b[-1]:
            bend = 40
        s.append(r"\draw[%s] (%s) to[bend left=%.0f] (%s);" % (line_style(a, b), a, bend, b))
    s.append(r"\node[font=\scriptsize] at (%.2f,-0.55) {(%s)\;$\times%d$};" % (W / 2, letter, mult))
    s.append(r"\end{tikzpicture}")
    return "\n".join(s)

def figure(graphs, hadrons, out, letters):
    body = [PREAMBLE, r"\setlength{\tabcolsep}{2.5pt}\begin{tabular}{@{}" + "c" * len(graphs) + "@{}}"]
    body.append(" & ".join(diagram(e, hadrons, letters[i], m) for i, (m, e) in enumerate(graphs)) + r"\\")
    body.append(r"\end{tabular}")
    body.append(r"\end{document}")
    open(out, "w").write("\n".join(body))

def by_key(graphs):
    # cross-slice d lines first, then the most terms first
    return sorted(graphs, key=lambda g: (-g[0]))

d = sys.argv[1]
piN = by_key(read(d + "/g_piN.txt"))
figure(piN, ["N1", "P1", "N0", "P0"], sys.argv[2] + "/piN_piN_diagrams.tex", "abcd")
dpn = read(d + "/g_dpn1.txt") + read(d + "/g_dpn2.txt")
body = [PREAMBLE, r"\setlength{\tabcolsep}{2.5pt}\begin{tabular}{@{}cc@{}}",
        diagram(dpn[0][1], ["D1", "N0", "P0"], "a", dpn[0][0]) + " & " +
        diagram(dpn[1][1], ["N1", "P1", "D0"], "b", dpn[1][0]) + r"\\",
        r"\end{tabular}", r"\end{document}"]
open(sys.argv[2] + "/piN_Delta_diagrams.tex", "w").write("\n".join(body))
print([g[0] for g in piN], [g[0] for g in dpn])
