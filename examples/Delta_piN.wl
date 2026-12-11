(* ::Package:: *)

(* ========================================================================== *)
(*  pi N -> Delta  and  Delta -> pi N  (pi+ p <-> Delta++) with DistillWick   *)
(*                                                                            *)
(*  1. operators, written with the letters of c2pt_Delta_piN.jl               *)
(*  2. Wick contraction and export   -> dpn1/dpn2_contractions.jl             *)
(*  3. comparison with dpn_contr1/2 and dpn_sign of c2pt_Delta_piN.jl         *)
(*                                                                            *)
(*  Run (UTF-8 is needed for the Greek letters):                              *)
(*    wolframscript -code 'Get["Delta_piN.wl", CharacterEncoding -> "UTF8"]'  *)
(* ========================================================================== *)

here = If[$InputFileName =!= "",
  DirectoryName[$InputFileName],
  NotebookDirectory[]
];
Get[FileNameJoin[{here, "..", "DistillWick.wl"}], CharacterEncoding -> "UTF8"];


(* -------------------------------------------------------------------------- *)
(*  1. Operators                                                              *)
(* -------------------------------------------------------------------------- *)
(*  Gam[3] = C gamma_+ of the Delta (Cgp), Gam[1] = C gamma_5, Gam[2] = g5.   *)
(*  Source operators: conjugation rule of the md.                             *)

(* ---- type 1: pi N (source, t0) -> Delta (sink, t1); letters of dpn_contr1 *)
(*  Delta++  Eps[a, b, c], spins α (open), β, γ;  Γ3 on βγ;  P = 0            *)
(*  proton   Eps[f, g, h], spins ζ (open), η, θ;  Γ1 on ηθ                    *)
(*  pi+      DD[i, j],     spins ι, κ;            Γ2 on ικ                    *)

deltaSink = Eps[a, b, c] Gam[3, β, γ] *
  Quark[u, α, a, t1] ** Quark[u, β, b, t1] ** Quark[u, γ, c, t1];

protonSource = Eps[f, g, h] GamBar[1, θ, η] *
  AntiQuark[d, θ, h, t0] ** AntiQuark[u, η, g, t0] ** AntiQuark[u, ζ, f, t0];

pionSource = DD[i, j] GamBar[2, ι, κ] *
  AntiQuark[u, ι, i, t0] ** Quark[d, κ, j, t0];

(* Obar of O = N pi is pibar Nbar *)
correlator1 = deltaSink ** pionSource ** protonSource;


(* ---- type 2: Delta (source, t0) -> pi N (sink, t1); letters of dpn_contr2 *)
(*  proton   Eps[f, g, h], spins ζ (open), η, θ;  Γ1 on ηθ                    *)
(*  pi+      DD[j, i],     spins κ, ι;            Γ2 on κι                    *)
(*  Delta++  Eps[a, b, c], spins α (open), β, γ;  Γ3 on βγ;  P = 0            *)

protonSink = Eps[f, g, h] Gam[1, η, θ] *
  Quark[u, ζ, f, t1] ** Quark[u, η, g, t1] ** Quark[d, θ, h, t1];

pionSink = DD[j, i] Gam[2, κ, ι] *
  AntiQuark[d, κ, j, t1] ** Quark[u, ι, i, t1];

deltaSource = Eps[a, b, c] GamBar[3, γ, β] *
  AntiQuark[u, γ, c, t0] ** AntiQuark[u, β, b, t0] ** AntiQuark[u, α, a, t0];

correlator2 = protonSink ** pionSink ** deltaSource;


(* -------------------------------------------------------------------------- *)
(*  2. Wick contraction and export                                            *)
(* -------------------------------------------------------------------------- *)

timeLabels = {t1 -> "sk", t0 -> "so"};

terms1 = WickContract[correlator1];
(* Delta at P = 0: no y among the output indices, so the sink block has no momentum *)
exported1 = ExportEinsum[terms1, {α, ζ, z}, "TimeLabels" -> timeLabels];

terms2 = WickContract[correlator2];
(* pi N at the sink carries y; the production code calls the same index z *)
exported2 = ExportEinsum[terms2, {ζ, α, y}, "TimeLabels" -> timeLabels];

(* one Julia file per type *)
WriteJulia[FileNameJoin[{here, "output", "dpn1_contractions.jl"}], "dpn1", exported1];
WriteJulia[FileNameJoin[{here, "output", "dpn2_contractions.jl"}], "dpn2", exported2];

Print["type 1 (pi N -> Delta): ", Length[exported1], " Wick terms"];
Do[Print[entry["Coef"], "   ", entry["String"]], {entry, exported1}];
Print[""];
Print["type 2 (Delta -> pi N): ", Length[exported2], " Wick terms"];
Do[Print[entry["Coef"], "   ", entry["String"]], {entry, exported2}];
Print[""];


(* -------------------------------------------------------------------------- *)
(*  3. Comparison with c2pt_Delta_piN.jl                                      *)
(* -------------------------------------------------------------------------- *)
(*  Every term is compared as the sorted list of {argument, indices}.         *)
(*  Source gamma matrices of the production code, in the names used here:     *)
(*    type 1:  cg5_d "ηθ" (ubar, dbar)   ->  GamBar1 "θη"  (indices reversed)  *)
(*             g5_d  "ικ"                ->  GamBar2 "ικ"  (GamBar2 = -g5)     *)
(*    type 2:  cgp_so_d = conj(Cgp) "βγ" ->  GamBar3 "γβ"  (indices reversed)  *)

prodContr1 = {
  "abc,αιai,βηbg,γζcf,κθjh,fghz,ijz,βγ,ηθ,ικ->αζz",
  "abc,αηag,βιbi,γζcf,κθjh,fghz,ijz,βγ,ηθ,ικ->αζz",
  "abc,αιai,βζbf,γηcg,κθjh,fghz,ijz,βγ,ηθ,ικ->αζz",
  "abc,αζaf,βιbi,γηcg,κθjh,fghz,ijz,βγ,ηθ,ικ->αζz",
  "abc,αηag,βζbf,γιci,κθjh,fghz,ijz,βγ,ηθ,ικ->αζz",
  "abc,αζaf,βηbg,γιci,κθjh,fghz,ijz,βγ,ηθ,ικ->αζz"
};
prodContr2 = {
  "abc,ιαia,ηβgb,ζγfc,θκhj,fghz,jiz,βγ,ηθ,κι->ζαz",
  "abc,ηαga,ιβib,ζγfc,θκhj,fghz,jiz,βγ,ηθ,κι->ζαz",
  "abc,ιαia,ζβfb,ηγgc,θκhj,fghz,jiz,βγ,ηθ,κι->ζαz",
  "abc,ζαfa,ιβib,ηγgc,θκhj,fghz,jiz,βγ,ηθ,κι->ζαz",
  "abc,ηαga,ζβfb,ιγic,θκhj,fghz,jiz,βγ,ηθ,κι->ζαz",
  "abc,ζαfa,ηβgb,ιγic,θκhj,fghz,jiz,βγ,ηθ,κι->ζαz"
};
prodSign = {1, -1, -1, 1, 1, -1};

(* production argument names, renamed to the names of the export *)
prodArgs1 = {"vvv_sk", "u_sosk", "u_sosk", "u_sosk", "d_soso", "vvv_so", "vdv_so",
             "Gam3", "GamBar1", "GamBar2"};
prodArgs2 = {"vvv_so", "u_sosk", "u_sosk", "u_sosk", "d_sksk", "vvv_sk", "vdv_sk",
             "GamBar3", "Gam1", "Gam2"};


(* sorted list of {argument, indices} of one einsum string *)
tensorSet[string_String, args_List] := Module[{inputs},
  inputs = StringSplit[First[StringSplit[string, "->"]], ","];
  Sort[Transpose[{args, inputs}]]
];

(* production term in the form of the export; `reversed` names the source   *)
(* gamma matrix whose two indices are swapped                               *)
prodTensorSet[string_String, args_List, reversed_String] := Module[{set},
  set = tensorSet[string, args];
  Sort[Replace[set, {reversed, idx_} :> {reversed, StringReverse[idx]}, {1}]]
];

(* ratio DistillWick coef / production sign for every production term       *)
compare[label_, prodStrings_, prodArgs_, reversed_, exported_] := Module[
  {ourTerms, prodSet, match, ours},

  ourTerms = Table[
    {tensorSet[entry["String"], entry["Args"]], entry["Coef"]},
    {entry, exported}
  ];

  Print[label, ":  term   sign   DistillWick coef   ratio"];
  Table[
    prodSet = prodTensorSet[prodStrings[[k]], prodArgs, reversed];
    match = Cases[ourTerms, {prodSet, _}];
    If[Length[match] != 1,
      Print["  [", k, "]  no match (", Length[match], " found)"];
      Missing["NoMatch"],
      ours = match[[1, 2]];
      Print["  [", k, "]     ", prodSign[[k]], "      ", ours,
            "                 ", ours / prodSign[[k]]];
      ours / prodSign[[k]]
    ],
    {k, Length[prodStrings]}
  ]
];

ratios1 = compare["type 1, pi N -> Delta", prodContr1, prodArgs1, "GamBar1", exported1];
(* the production code names the pi N momentum z; DistillWick uses y at the sink *)
prodContr2y = Table[StringReplace[string, "z" -> "y"], {string, prodContr2}];
ratios2 = compare["type 2, Delta -> pi N", prodContr2y, prodArgs2, "GamBar3", exported2];

Print[""];
Print["type 1: matched ", Count[ratios1, _Integer], " of 6, ratios ", Union[ratios1]];
Print["type 2: matched ", Count[ratios2, _Integer], " of 6, ratios ", Union[ratios2]];
