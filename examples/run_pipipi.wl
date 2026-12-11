(* ::Package:: *)

(* pi+ pi+ pi+ -> pi+ pi+ pi+: Wick contraction. Open in Mathematica and evaluate. *)
(* Reference: PyTorTractor, test/wick_reference/manifest.json,               *)
(*            entry "3h_pi+pi+pi+": 36 diagrams.                            *)

Get[FileNameJoin[{NotebookDirectory[], "..", "DistillWick.wl"}],
  CharacterEncoding -> "UTF8"];


(* pi+ = dbar gamma5 u at the sink t1, three pions with their own indices *)
pion1Sink = DD[a, b] Gam[2, α, β] AntiQuark[d, α, a, t1] ** Quark[u, β, b, t1];
pion2Sink = DD[c, d] Gam[2, γ, δ] AntiQuark[d, γ, c, t1] ** Quark[u, δ, d, t1];
pion3Sink = DD[e, f] Gam[2, ϵ, ζ] AntiQuark[d, ϵ, e, t1] ** Quark[u, ζ, f, t1];

(* conjugate pi+ = ubar gamma5bar d at the source t0 *)
pion1Source = DD[g, h] GamBar[2, η, θ] AntiQuark[u, η, g, t0] ** Quark[d, θ, h, t0];
pion2Source = DD[i, j] GamBar[2, ι, κ] AntiQuark[u, ι, i, t0] ** Quark[d, κ, j, t0];
pion3Source = DD[k, l] GamBar[2, λ, μ] AntiQuark[u, λ, k, t0] ** Quark[d, μ, l, t0];


(* Wick contraction.                                                        *)
(* Note: never use an index name (a, b, ..., α, ...) as a Table iterator.  *)
correlator = pion1Sink ** pion2Sink ** pion3Sink **
  pion3Source ** pion2Source ** pion1Source;

terms = WickContract[correlator];
Length[terms]


(* number of closed quark loops of one term: each pion is a vertex,       *)
(* each propagator an edge; every connected piece is one quark loop        *)
pionOfColor = {a -> 1, b -> 1, c -> 2, d -> 2, e -> 3, f -> 3,
               g -> 4, h -> 4, i -> 5, j -> 5, k -> 6, l -> 6};

numberOfLoops[WickTerm[_, _, props_]] := Length[ConnectedComponents[
  Graph[Range[6],
    Table[
      UndirectedEdge[p[[3, 1]] /. pionOfColor, p[[3, 2]] /. pionOfColor],
      {p, props}
    ]
  ]
]];


(* terms sorted by the number of loops; coefficient should be (-1)^loops *)
loopClasses = GatherBy[terms, numberOfLoops];
Grid[
  Join[
    {{"loops", "number of terms", "coefficients"}},
    Table[
      {numberOfLoops[First[class]], Length[class],
       DeleteDuplicates[Table[term[[1]], {term, class}]]},
      {class, loopClasses}
    ]
  ],
  Frame -> All
]


(* all terms, grouped by propagator type *)
groups = GroupWickTerms[terms];
Length[groups]
Column[groups[[1, 2]]]
