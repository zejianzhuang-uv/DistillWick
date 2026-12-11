# TikZ figure of the 36 Wick terms of pi+pi+pi+ -> pi+pi+pi+ from DistillWick output.
# Same colours as make_sigmaN_tikz.py: sink t1 on the left, source t0 on the right,
# blue = line t0 -> t1, red = line t1 -> t0.
#
# usage: python3 make_pipipi_tikz.py pipipi_terms.txt out.tex [classes.tex]
# Input line: <coef> <loops> <flavor>:<qbar pion>><q pion> ...
# Pions 1, 2, 3 are at the sink t1, pions 4, 5, 6 (= pi1, pi2, pi3 bar) at the source t0.
import sys

terms_file, out_file = sys.argv[1], sys.argv[2]

terms = []
for line in open(terms_file):
    w = line.split()
    if not w:
        continue
    coef, loops = int(w[0]), int(w[1])
    edges = []
    for e in w[2:]:
        flavor, rest = e.split(":")
        a, b = rest.split(">")
        edges.append((flavor, int(a), int(b)))
    terms.append((coef, loops, edges))

STYLE = r"""\usepackage{xcolor}
\usepackage{tikz}
\usetikzlibrary{arrows.meta}
\definecolor{cfwd}{RGB}{31,94,184}
\definecolor{cbwd}{RGB}{200,55,45}
\definecolor{cpion}{RGB}{142,68,173}
\tikzset{pion/.style={circle, draw=cpion!80!black, fill=cpion!15, line width=0.8pt,
                      minimum size=5.5mm, inner sep=0pt, font=\scriptsize},
         fwd/.style={->, line width=1pt, cfwd},
         bwd/.style={->, line width=1pt, cbwd},
         sinkband/.style={fill=cfwd!6},
         srcband/.style={fill=cbwd!6},
         badge/.style={rounded corners=2pt, fill=black!6, font=\scriptsize, inner sep=2pt}}
"""

def is_sink(k):
    return k <= 3

def pos(k):
    x = 0.0 if is_sink(k) else 3.0
    y = {1: 2.2, 2: 1.1, 3: 0.0, 4: 2.2, 5: 1.1, 6: 0.0}[k]
    return x, y

def diagram(term, badge, scale):
    coef, loops, edges = term
    s = [r"\begin{tikzpicture}[>={Stealth[length=1.7mm]}, scale=%.2f, transform shape]" % scale]
    s.append(r"\fill[sinkband, rounded corners=3pt] (-0.45,-0.45) rectangle (0.45,2.65);")
    s.append(r"\fill[srcband, rounded corners=3pt] (2.55,-0.45) rectangle (3.45,2.65);")
    s.append(r"\node[font=\tiny, text=black!55] at (0,2.85) {$t_1$};")
    s.append(r"\node[font=\tiny, text=black!55] at (3,2.85) {$t_0$};")
    for k in range(1, 7):
        x, y = pos(k)
        s.append(r"\node[pion] (p%d) at (%.2f,%.2f) {$\pi$};" % (k, x, y))
    for flavor, a, b in edges:
        style = "fwd" if is_sink(b) else "bwd"     # q at the sink: line goes t0 -> t1
        s.append(r"\draw[%s] (p%d) to[bend left=14] (p%d);" % (style, a, b))
    s.append(r"\node[badge] at (1.5,-0.85) {%s};" % badge)
    s.append(r"\end{tikzpicture}")
    return "\n".join(s)

def sign(coef):
    return "$+1$" if coef > 0 else "$-1$"

classes = {3: [], 2: [], 1: []}
for t in sorted(terms, key=lambda t: -t[1]):
    classes[t[1]].append(t)

# representative of a class: the term whose lines are most horizontal
def tilt(term):
    return sum(abs(pos(a)[1] - pos(b)[1]) for _, a, b in term[2])

titles = {3: "3 loops: three separate pions",
          2: "2 loops: two pions exchange, one alone",
          1: "1 loop through all six pions"}
reps = {L: min(classes[L], key=tilt) for L in (3, 2, 1)}

legend = r"""\begin{tikzpicture}[>={Stealth[length=1.7mm]}, every node/.style={font=\small}]
  \node[pion] at (0,0) {$\pi$}; \node[right] at (0.35,0) {pion};
  \draw[fwd] (2.2,0) -- (3.0,0); \node[right] at (3.05,0) {$u$: $t_0\to t_1$};
  \draw[bwd] (5.2,0) -- (6.0,0); \node[right] at (6.05,0) {$d$: $t_1\to t_0$};
\end{tikzpicture}"""

doc = [r"""\documentclass[a4paper,10pt]{article}
\usepackage[margin=1.7cm]{geometry}
\usepackage{amsmath}
""" + STYLE + r"""\usepackage{titlesec}
\titleformat{\subsection}{\large\bfseries\color{cfwd!70!black}}{}{0pt}{}[\vspace{-2pt}{\color{cfwd!40}\titlerule[0.8pt]}]
\pagestyle{empty}
\begin{document}
\begin{center}{\Large Wick contractions of $\pi^+\pi^+\pi^+ \to \pi^+\pi^+\pi^+$ (DistillWick)}\end{center}

\noindent\textbf{Operators.} Sink $\pi^+_k(t_1) = \bar d\,\Gamma_2\,u$, source $\bar\pi^+_k(t_0) = \bar u\,\bar\Gamma_2\,d$, $k = 1,2,3$.

\noindent\textbf{How to read.} Sink $t_1$ on the left, source $t_0$ on the right. An arrow is a propagator from $\bar q$ to $q$:
every $u$ line runs from the source to the sink (blue), every $d$ line from the sink back to the source (red).
A blue and a red line together close a quark loop.

\noindent\textbf{Result.} $3!\times3! = 36$ terms (PyTorTractor also lists 36). The coefficient is always
$(-1)^{\text{number of loops}}$: every closed fermion loop gives $-1$.

\begin{center}
""" + legend + r"""
\end{center}

\begin{center}
\begin{tabular}{ccc}
"""]
doc.append(" & ".join(diagram(reps[L], titles[L].split(":")[0], 1.0) for L in (3, 2, 1)) + r"\\[4pt]")
doc.append(" & ".join(r"\small %d terms, coefficient %s" % (len(classes[L]), sign(reps[L][0]))
                      for L in (3, 2, 1)) + r"\\")
doc.append(r"""\end{tabular}
\end{center}
""")

number = 0
for L in (3, 2, 1):
    doc.append(r"\subsection*{%s (%d terms)}" % (titles[L], len(classes[L])))
    doc.append(r"\noindent")
    for j, t in enumerate(classes[L]):
        number += 1
        doc.append(r"\begin{minipage}{0.163\textwidth}\centering")
        doc.append(diagram(t, r"\#%d\;%s" % (number, sign(t[0])), 0.5))
        doc.append(r"\end{minipage}%")
        if (j + 1) % 6 == 0:
            doc.append(r"\par\medskip\noindent")
    doc.append("")

doc.append(r"\end{document}")
open(out_file, "w").write("\n".join(doc))

# optional: standalone picture with the three representatives (for slides)
if len(sys.argv) > 3:
    small = [r"""\documentclass[border=4pt]{standalone}
\usepackage{amsmath}
""" + STYLE + r"""\begin{document}
\begin{tabular}{ccc}"""]
    small.append(" & ".join(diagram(reps[L], "%d terms, %s" % (len(classes[L]), sign(reps[L][0])), 1.0)
                            for L in (3, 2, 1)) + r"\\")
    small.append(r"\end{tabular}")
    small.append(r"\end{document}")
    open(sys.argv[3], "w").write("\n".join(small))

print(len(terms), {L: len(v) for L, v in classes.items()})
