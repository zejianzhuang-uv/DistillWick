(* ::Package:: *)

(* ========================================================================== *)
(*  pi Delta and pi pi N with total isospin I = 5/2 (highest charge state)    *)
(*                                                                            *)
(*  Two coupled channels: pi+ Delta++ and pi+ pi+ p. No single-baryon state,  *)
(*  no pi0, so no annihilation inside one time slice. Example of a            *)
(*  two-channel matrix with a three-hadron operator.                          *)
(*                                                                            *)
(*    C11 = pi+ Delta++ -> pi+ Delta++      expected 4! x 1  =  24 Wick terms *)
(*    C12 = pi+ pi+ p  -> pi+ Delta++       expected 4! x 2! =  48            *)
(*    C22 = pi+ pi+ p  -> pi+ pi+ p         expected 4! x 3! = 144            *)
(*                                                                            *)
(*  Reference: PyTorTractor test/wick_reference: "2h_Delta++_pi+" and         *)
(*  "3h_p_pi+pi+".                                                            *)
(*  Open in Mathematica and evaluate the notebook.                            *)
(* ========================================================================== *)

Get[FileNameJoin[{NotebookDirectory[], "..", "DistillWick.wl"}],
  CharacterEncoding -> "UTF8"];


(* -------------------------------------------------------------------------- *)
(*  Operators. Gam[1] = C gamma5 (nucleon), Gam[2] = gamma5 (pion),           *)
(*  Gam[3] = C gamma+ (Delta). Sink at t1, source (conjugates) at t0.         *)
(*  Every operator has its own color and spin letters.                        *)
(* -------------------------------------------------------------------------- *)

(* ---- sink, t1 ---- *)
(* Delta++: colors a b c, open spin α *)
deltaSink = Eps[a, b, c] Gam[3, β, γ] *
  Quark[u, α, a, t1] ** Quark[u, β, b, t1] ** Quark[u, γ, c, t1];

(* proton: colors f g h, open spin ζ *)
protonSink = Eps[f, g, h] Gam[1, η, θ] *
  Quark[u, ζ, f, t1] ** Quark[u, η, g, t1] ** Quark[d, θ, h, t1];

(* pi+ A and pi+ B *)
pionSinkA = DD[d, e] Gam[2, δ, ϵ] AntiQuark[d, δ, d, t1] ** Quark[u, ϵ, e, t1];
pionSinkB = DD[i, j] Gam[2, ι, κ] AntiQuark[d, ι, i, t1] ** Quark[u, κ, j, t1];

(* ---- source, t0 (conjugation rule of docs/conventions.md) ---- *)
(* Delta++ bar: colors k l m, open spin λ *)
deltaSource = Eps[k, l, m] GamBar[3, ν, μ] *
  AntiQuark[u, ν, m, t0] ** AntiQuark[u, μ, l, t0] ** AntiQuark[u, λ, k, t0];

(* proton bar: colors r s v, open spin τ *)
protonSource = Eps[r, s, v] GamBar[1, φ, υ] *
  AntiQuark[d, φ, v, t0] ** AntiQuark[u, υ, s, t0] ** AntiQuark[u, τ, r, t0];

(* pi+ bar A and pi+ bar B *)
pionSourceA = DD[n, o] GamBar[2, ρ, σ] AntiQuark[u, ρ, n, t0] ** Quark[d, σ, o, t0];
pionSourceB = DD[w, x] GamBar[2, χ, ψ] AntiQuark[u, χ, w, t0] ** Quark[d, ψ, x, t0];


(* -------------------------------------------------------------------------- *)
(*  Correlators: O(t1) ** Obar(t0); the conjugate of O = A B is Bbar Abar.    *)
(*  pi Delta = Delta pi_A,  pi pi N = p pi_A pi_B                             *)
(* -------------------------------------------------------------------------- *)

c11 = deltaSink ** pionSinkA ** pionSourceA ** deltaSource;
c12 = deltaSink ** pionSinkA ** pionSourceB ** pionSourceA ** protonSource;
c22 = protonSink ** pionSinkA ** pionSinkB ** pionSourceB ** pionSourceA ** protonSource;

terms11 = WickContract[c11];
terms12 = WickContract[c12];
terms22 = WickContract[c22];

(* number of Wick terms: 24, 48, 144 *)
{Length[terms11], Length[terms12], Length[terms22]}

(* no pi0: MergeIsospin finds nothing to merge (same numbers again) *)
{Length[MergeIsospin[terms11]], Length[MergeIsospin[terms12]],
  Length[MergeIsospin[terms22]]}


(* -------------------------------------------------------------------------- *)
(*  Hadron-level graphs: each hadron is a vertex, each propagator an edge     *)
(*  from the hadron of the antiquark to the hadron of the quark.              *)
(* -------------------------------------------------------------------------- *)

hadronOfColor = {
  a -> "Delta(t1)", b -> "Delta(t1)", c -> "Delta(t1)",
  f -> "p(t1)", g -> "p(t1)", h -> "p(t1)",
  d -> "piA(t1)", e -> "piA(t1)", i -> "piB(t1)", j -> "piB(t1)",
  k -> "Delta(t0)", l -> "Delta(t0)", m -> "Delta(t0)",
  r -> "p(t0)", s -> "p(t0)", v -> "p(t0)",
  n -> "piA(t0)", o -> "piA(t0)", w -> "piB(t0)", x -> "piB(t0)"
};

hadronGraph[WickTerm[_, _, props_]] := Sort[Table[
  {prop[[3, 2]] /. hadronOfColor, prop[[3, 1]] /. hadronOfColor},
  {prop, props}
]];

(* number of distinct hadron graphs: C11 2 (PyTorTractor: 3 diagrams, which   *)
(* are 2 hadron graphs), C22 42 (PyTorTractor: 42)                            *)
{
  Length[DeleteDuplicates[Table[hadronGraph[term], {term, terms11}]]],
  Length[DeleteDuplicates[Table[hadronGraph[term], {term, terms12}]]],
  Length[DeleteDuplicates[Table[hadronGraph[term], {term, terms22}]]]
}

(* C11: sum of |coefficients| in each hadron graph. PyTorTractor: 6 and 18     *)
(* (its diagram 0 = 6; diagrams 1, 2 = 14 + 4 belong to one hadron graph)     *)
graphs11 = GatherBy[terms11, hadronGraph];
Table[Total[Table[Abs[term[[1]]], {term, group}]], {group, graphs11}]


(* -------------------------------------------------------------------------- *)
(*  Export: einsum strings and Julia files                                    *)
(*  Output: open spins at sink and source, momenta y (sink), z (source).      *)
(* -------------------------------------------------------------------------- *)

timeLabels = {t1 -> "sk", t0 -> "so"};
exported11 = ExportEinsum[terms11, {α, λ, y, z}, "TimeLabels" -> timeLabels];
exported12 = ExportEinsum[terms12, {α, τ, y, z}, "TimeLabels" -> timeLabels];
exported22 = ExportEinsum[terms22, {ζ, τ, y, z}, "TimeLabels" -> timeLabels];

outputDir = FileNameJoin[{NotebookDirectory[], "output"}];
WriteJulia[FileNameJoin[{outputDir, "piDelta_piDelta_contractions.jl"}], "pdpd", exported11];
WriteJulia[FileNameJoin[{outputDir, "pipiN_piDelta_contractions.jl"}], "ppnpd", exported12];
WriteJulia[FileNameJoin[{outputDir, "pipiN_pipiN_contractions.jl"}], "ppnppn", exported22];

(* pi Delta -> pi Delta in the distillation notation *)
DistillTable[exported11]
