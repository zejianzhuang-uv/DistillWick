# Quark-line diagrams of sigma N -> sigma N (I = 1/2) from DistillWick output.
# Input: sigmaN_net.txt, one topology class per line:
#   <number of nonzero terms> <coefficients> <edge> <edge> ...
# with an edge "X>Y" from the hadron of qbar (X) to the hadron of q (Y).
import sys
from collections import Counter

in_file, out_file = sys.argv[1], sys.argv[2]

classes = []
for line in open(in_file):
    w = line.split()
    if w:
        classes.append((int(w[0]), w[1], [tuple(e.split(">")) for e in w[2:]]))

# sink on the left (t1), source on the right (t0); N on top, the two pions below
pos = {"N1": (0, 2.2), "A1": (0, 1.1), "B1": (0, 0), "N0": (3.0, 2.2), "A0": (3.0, 1.1), "B0": (3.0, 0)}
label = {"N1": "N", "A1": r"\pi", "B1": r"\pi", "N0": "N", "A0": r"\pi", "B0": r"\pi"}

def components(edges):
    parent = {v: v for v in pos}
    def find(v):
        while parent[v] != v:
            v = parent[v]
        return v
    for a, b in edges:
        parent[find(a)] = find(b)
    groups = {}
    for v in pos:
        groups.setdefault(find(v), set()).add(v)
    return list(groups.values())

def category(edges):
    comps = components(edges)
    bubbles = sum(1 for c in comps if len({v[-1] for v in c}) == 1)   # one time slice only
    if len(comps) == 1:
        return 0, "connected"
    if bubbles == 0:
        return 1, "two pieces, both propagate from $t_0$ to $t_1$"
    if bubbles == 1:
        return 2, r"one vacuum bubble (a $\sigma$ loop inside one time slice)"
    return 3, r"two vacuum bubbles ($\langle\sigma\rangle\langle\sigma\rangle\, C_N$)"

# colour of a quark line by its direction in time
def line_style(a, b):
    if a[-1] == "0" and b[-1] == "1":
        return "fwd"            # source -> sink
    if a[-1] == "1" and b[-1] == "0":
        return "bwd"            # sink -> source
    return "same"               # inside one time slice

def diagram(edges, n_terms, number):
    s = [r"\begin{tikzpicture}[>={Stealth[length=1.7mm]}, scale=0.95]"]
    # time-slice bands and labels
    s.append(r"\fill[sinkband, rounded corners=3pt] (-0.45,-0.45) rectangle (0.45,2.65);")
    s.append(r"\fill[srcband, rounded corners=3pt] (2.55,-0.45) rectangle (3.45,2.65);")
    s.append(r"\node[font=\tiny, text=black!55] at (0,2.85) {$t_1$};")
    s.append(r"\node[font=\tiny, text=black!55] at (3,2.85) {$t_0$};")
    for v, (x, y) in pos.items():
        style = "nuc" if v[0] == "N" else "pion"
        s.append(r"\node[%s] (%s) at (%.2f,%.2f) {$%s$};" % (style, v, x, y, label[v]))
    seen = Counter()
    for a, b in edges:
        key = tuple(sorted((a, b)))
        k = seen[key]
        seen[key] += 1
        bend = 12 + 14 * k
        if a[-1] == b[-1]:
            bend = 38 + 14 * k
        s.append(r"\draw[%s] (%s) to[bend left=%d] (%s);" % (line_style(a, b), a, bend, b))
    s.append(r"\node[badge] at (1.5,-0.85) {\#%d \;\textbar\; %d terms};" % (number, n_terms))
    s.append(r"\end{tikzpicture}")
    return "\n".join(s)

doc = [r"""\documentclass[a4paper,10pt]{article}
\usepackage[margin=1.7cm]{geometry}
\usepackage{amsmath}
\usepackage{tikz}
\usetikzlibrary{arrows.meta}
\usepackage[colorlinks=true,urlcolor=blue!50!black]{hyperref}
\usepackage{xcolor}
\definecolor{cfwd}{RGB}{31,94,184}
\definecolor{cbwd}{RGB}{200,55,45}
\definecolor{csame}{RGB}{38,140,76}
\definecolor{cnuc}{RGB}{243,156,18}
\definecolor{cpion}{RGB}{142,68,173}
\tikzset{nuc/.style={circle, draw=cnuc!80!black, fill=cnuc!25, line width=0.8pt,
                     minimum size=6mm, inner sep=0pt, font=\scriptsize\bfseries},
         pion/.style={circle, draw=cpion!80!black, fill=cpion!15, line width=0.8pt,
                      minimum size=5.5mm, inner sep=0pt, font=\scriptsize},
         fwd/.style={->, line width=1pt, cfwd},
         bwd/.style={->, line width=1pt, cbwd},
         same/.style={->, line width=1pt, csame, densely dashed},
         sinkband/.style={fill=cfwd!6},
         srcband/.style={fill=cbwd!6},
         badge/.style={rounded corners=2pt, fill=black!6, font=\scriptsize, inner sep=2pt}}
\usepackage{titlesec}
\titleformat{\subsection}{\large\bfseries\color{cfwd!70!black}}{}{0pt}{}[\vspace{-2pt}{\color{cfwd!40}\titlerule[0.8pt]}]
\pagestyle{empty}
\begin{document}
\begin{center}{\Large Quark-line diagrams of $\sigma N\to\sigma N$, $I=1/2$ (DistillWick)}\end{center}

\noindent\textbf{Operator.} $\sigma N$ with $\sigma = (\pi\pi)_{I=0} = (\pi^+\pi^- + \pi^-\pi^+ + \pi^0\pi^0)/\sqrt3$,
$\pi^+ = \bar d\gamma_5 u$, $\pi^- = \bar u\gamma_5 d$, $\pi^0 = (\bar u\gamma_5 u - \bar d\gamma_5 d)/\sqrt2$, and the proton
$N = \varepsilon_{abc}\,u_a(u_b^T C\gamma_5 d_c)$; $I_3 = +1/2$. The source operators are the conjugates.

\noindent\textbf{Counting.}
\begin{itemize}
  \item \texttt{WickContract} gives 6624 Wick terms (all flavor components of $\sigma$).
  \item With $m_u = m_d$ the $u$ and $d$ propagators are equal. Adding terms that become identical
        leaves 1378 nonzero terms; the rest cancel.
  \item Ignoring flavor and the order of the two pions at each time, the terms fall into 66 quark-line
        topologies; \textbf{31 survive}, 35 cancel completely. Every topology with a single-pion loop
        cancels, as it must: $\mathrm{tr}[\gamma_5 S_u] - \mathrm{tr}[\gamma_5 S_d] = 0$.
\end{itemize}

\noindent\textbf{How to read.} Sink $t_1$ on the left, source $t_0$ on the right; the nucleon on top, the two pions below.
An arrow is a quark propagator from the hadron of $\bar q$ to the hadron of $q$. The badge gives the topology number and the
number of nonzero terms.

\begin{center}
\begin{tikzpicture}[>={Stealth[length=1.7mm]}, every node/.style={font=\small}]
  \node[nuc] at (0,0) {$N$}; \node[right] at (0.35,0) {nucleon};
  \node[pion] at (2.4,0) {$\pi$}; \node[right] at (2.75,0) {pion};
  \draw[fwd] (4.6,0) -- (5.4,0); \node[right] at (5.45,0) {$t_0\to t_1$};
  \draw[bwd] (7.0,0) -- (7.8,0); \node[right] at (7.85,0) {$t_1\to t_0$};
  \draw[same] (9.4,0) -- (10.2,0); \node[right] at (10.25,0) {same time slice};
\end{tikzpicture}
\end{center}
"""]

order = sorted(range(len(classes)), key=lambda i: (category(classes[i][2])[0], -classes[i][0]))
current = None
count = 0
number = 0
for i in order:
    n, coefs, edges = classes[i]
    cat, name = category(edges)
    if cat != current:
        if current is not None:
            doc.append(r"\par")
        members = sum(1 for c in classes if category(c[2])[0] == cat)
        doc.append(r"\subsection*{%s (%d topolog%s)}"
                   % (name[0].upper() + name[1:], members, "y" if members == 1 else "ies"))
        doc.append(r"\noindent")
        current, count = cat, 0
    count += 1
    doc.append(r"\begin{minipage}{0.32\textwidth}\centering")
    number += 1
    doc.append(diagram(edges, n, number))
    doc.append(r"\end{minipage}%")
    if count % 3 == 0:
        doc.append(r"\par\medskip\noindent")

doc.append(r"\end{document}")
open(out_file, "w").write("\n".join(doc))
cats = Counter(category(c[2])[0] for c in classes)
print(len(classes), dict(cats))
