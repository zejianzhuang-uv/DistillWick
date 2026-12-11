(* ::Package:: *)

(* sigma N -> sigma N, the (pi pi)_{I=0} N operator with I = 1/2, I3 = +1/2.      *)
(* sigma = (pi+ pi- + pi- pi+ + pi0 pi0)/Sqrt[3] = pi.pi/Sqrt[3], an isoscalar,   *)
(* with pi+ = dbar g5 u, pi- = ubar g5 d, pi0 = (ubar g5 u - dbar g5 d)/Sqrt[2]. *)
(* Open in Mathematica and evaluate.                                              *)

Get[FileNameJoin[{NotebookDirectory[], "..", "DistillWick.wl"}],
  CharacterEncoding -> "UTF8"];


(* -------------------------------------------------------------------------- *)
(*  Mesons. Slot A and slot B are the two pions of sigma; every slot and time  *)
(*  has its own index letters.                                                 *)
(* -------------------------------------------------------------------------- *)

(* qbar Gamma_2 q at the sink t1: antiquark flavor fb, quark flavor fq *)
mesonSink[fb_, fq_, "A"] :=
  DD[d, e] Gam[2, δ, ϵ] AntiQuark[fb, δ, d, t1] ** Quark[fq, ϵ, e, t1];
mesonSink[fb_, fq_, "B"] :=
  DD[f, g] Gam[2, ζ, η] AntiQuark[fb, ζ, f, t1] ** Quark[fq, η, g, t1];

(* conjugate meson at the source t0: qbar Gammabar_2 q, flavors as written *)
mesonSource[fb_, fq_, "A"] :=
  DD[k, l] GamBar[2, θ, ι] AntiQuark[fb, θ, k, t0] ** Quark[fq, ι, l, t0];
mesonSource[fb_, fq_, "B"] :=
  DD[m, n] GamBar[2, κ, λ] AntiQuark[fb, κ, m, t0] ** Quark[fq, λ, n, t0];

(* pions in one slot *)
piPlusSink[slot_]  := mesonSink[d, u, slot];
piMinusSink[slot_] := mesonSink[u, d, slot];
piZeroSink[slot_]  := (mesonSink[u, u, slot] - mesonSink[d, d, slot])/Sqrt[2];

(* conjugates: pi+bar = ubar d, pi-bar = dbar u, pi0bar = (ubar u - dbar d)/Sqrt[2] *)
piPlusSource[slot_]  := mesonSource[u, d, slot];
piMinusSource[slot_] := mesonSource[d, u, slot];
piZeroSource[slot_]  := (mesonSource[u, u, slot] - mesonSource[d, d, slot])/Sqrt[2];

sigmaSink = (
  piPlusSink["A"] ** piMinusSink["B"] +
  piMinusSink["A"] ** piPlusSink["B"] +
  piZeroSink["A"] ** piZeroSink["B"]
)/Sqrt[3];

sigmaSource = (
  piMinusSource["B"] ** piPlusSource["A"] +
  piPlusSource["B"] ** piMinusSource["A"] +
  piZeroSource["B"] ** piZeroSource["A"]
)/Sqrt[3];


(* -------------------------------------------------------------------------- *)
(*  Proton                                                                     *)
(* -------------------------------------------------------------------------- *)

protonSink = Eps[a, b, c] Gam[1, β, γ] *
  Quark[u, α, a, t1] ** Quark[u, β, b, t1] ** Quark[d, γ, c, t1];

protonSource = Eps[o, r, s] GamBar[1, ξ, ν] *
  AntiQuark[d, ξ, s, t0] ** AntiQuark[u, ν, r, t0] ** AntiQuark[u, μ, o, t0];


(* -------------------------------------------------------------------------- *)
(*  Wick contraction                                                           *)
(* -------------------------------------------------------------------------- *)

terms = WickContract[protonSink ** sigmaSink ** sigmaSource ** protonSource];
Length[terms]


(* -------------------------------------------------------------------------- *)
(*  Export: einsum strings and a Julia file                                    *)
(*  Output: proton spins alpha (sink), mu (source), momenta y (sink), z (source).*)
(*  The two pions of one time are vdv_sk1, vdv_sk2 (letters de, fg) and        *)
(*  vdv_so1, vdv_so2 (letters kl, mn).                                         *)
(* -------------------------------------------------------------------------- *)

(* m_u = m_d: u, d -> q, equal terms added, zeros dropped (6624 -> 1378) *)
merged = MergeIsospin[terms];
Length[merged]

exported = ExportEinsum[merged, {α, μ, y, z}, "TimeLabels" -> {t1 -> "sk", t0 -> "so"}];
WriteJulia[FileNameJoin[{NotebookDirectory[], "output", "sigmaN_contractions.jl"}],
  "sn", exported];
Length[GroupTerms[exported]]


(* -------------------------------------------------------------------------- *)
(*  Quark-line topology of a term                                              *)
(*  Vertices: N1, A1, B1 at the sink t1 and N0, A0, B0 at the source t0.       *)
(*  Edge: from the hadron of qbar to the hadron of q. The flavor is dropped    *)
(*  (m_u = m_d), and the two pions at each time can be swapped.                *)
(* -------------------------------------------------------------------------- *)

hadronOfColor = {
  a -> "N1", b -> "N1", c -> "N1", d -> "A1", e -> "A1", f -> "B1", g -> "B1",
  k -> "A0", l -> "A0", m -> "B0", n -> "B0", o -> "N0", r -> "N0", s -> "N0"
};

edgesOf[WickTerm[_, _, props_]] := Sort[Table[
  {prop[[3, 2]] /. hadronOfColor, prop[[3, 1]] /. hadronOfColor},
  {prop, props}
]];

swapSink   = {"A1" -> "B1", "B1" -> "A1"};
swapSource = {"A0" -> "B0", "B0" -> "A0"};

(* the smallest of the four relabelled edge lists is the topology *)
topologyOf[term_] := Module[{edges, versions},
  edges = edgesOf[term];
  versions = {
    edges,
    Sort[edges /. swapSink],
    Sort[edges /. swapSource],
    Sort[edges /. swapSink /. swapSource]
  };
  First[Sort[versions]]
];

classes = GatherBy[terms, topologyOf];

(* per class: topology, number of Wick terms, sum of coefficients *)
classTable = SortBy[
  Table[
    {topologyOf[First[class]], Length[class], Total[Table[term[[1]], {term, class}]]},
    {class, classes}
  ],
  Function[entry, -entry[[2]]]          (* most terms first *)
];

Length[classTable]
Grid[
  Join[
    {{"#", "edges (qbar hadron -> q hadron)", "Wick terms", "sum of coef"}},
    Table[
      Join[{row}, {Row[classTable[[row, 1]], " "]}, Rest[classTable[[row]]]],
      {row, Length[classTable]}
    ]
  ],
  Frame -> All, Alignment -> Left
]


(* -------------------------------------------------------------------------- *)
(*  Isospin limit: u and d propagators are equal. Terms that become identical  *)
(*  when the flavor is dropped are added; many of them cancel.                 *)
(* -------------------------------------------------------------------------- *)

unflavored[WickTerm[_, _, props_]] := Sort[Table[
  Prop[prop[[2]], prop[[3]], prop[[4]]],
  {prop, props}
]];

netGroups = GatherBy[terms, unflavored];
netTerms = Table[
  {topologyOf[First[grp]], Simplify[Total[Table[term[[1]], {term, grp}]]]},
  {grp, netGroups}
];
netNonzero = Select[netTerms, Function[entry, entry[[2]] =!= 0]];

(* 6624 Wick terms -> 1378 nonzero terms in 31 topologies *)
{Length[terms], Length[netNonzero], Length[DeleteDuplicates[netNonzero[[All, 1]]]]}
