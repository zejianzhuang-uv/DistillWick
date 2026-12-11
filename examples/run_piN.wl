(* ::Package:: *)

(* pi N -> pi N: Wick contraction and einsum strings. Open in Mathematica and evaluate. *)

Get[FileNameJoin[{NotebookDirectory[], "..", "DistillWick.wl"}], CharacterEncoding -> "UTF8"];


(* operators *)
protonSink = Eps[a, b, c] Gam[1, \[Beta], \[Gamma]] *
  Quark[u, \[Alpha], a, t1] ** Quark[u, \[Beta], b, t1] ** Quark[d, \[Gamma], c, t1];

pionSink = DD[d, e] Gam[2, \[Delta], \[Epsilon]] *
  AntiQuark[d, \[Delta], d, t1] ** Quark[u, \[Epsilon], e, t1];

pionSource = DD[i, j] GamBar[2, \[Iota], \[Kappa]] *
  AntiQuark[u, \[Iota], i, t0] ** Quark[d, \[Kappa], j, t0];

protonSource = Eps[f, g, h] GamBar[1, \[Theta], \[Eta]] *
  AntiQuark[d, \[Theta], h, t0] ** AntiQuark[u, \[Eta], g, t0] ** AntiQuark[u, \[Zeta], f, t0];


(* Wick contraction *)
terms = WickContract[protonSink ** pionSink ** pionSource ** protonSource];

(* terms grouped by propagator type: flavor and the two time slices of every propagator *)
groups = GroupWickTerms[terms];

(* {d, t1, t1}  ->  d(t1<-t1) *)
typeLabel[{flavor_, tq_, tqbar_}] := Row[{flavor, "(", tq, "\[LeftArrow]", tqbar, ")"}];

Column[
  Table[
    Column[{
      Style[Row[{"group ", n, ":  ",
        Row[Table[typeLabel[p], {p, groups[[n, 1]]}], ", "]}], Bold],
      Column[groups[[n, 2]]]
    }],
    {n, Length[groups]}
  ],
  Spacings -> 2
]


(* einsum strings *)
exported = ExportEinsum[terms, {\[Alpha], \[Zeta], y, z},
  "TimeLabels" -> {t1 -> "sk", t0 -> "so"}
];
Column[Table[Row[{entry["Coef"], "   ", entry["String"]}], {entry, exported}]]


(* the same terms in distillation form: one table per group *)
DistillTable[exported]
