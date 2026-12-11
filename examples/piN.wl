(* ::Package:: *)

(* ========================================================================== *)
(*  pi N -> pi N  (pi+ p) with DistillWick                                    *)
(*                                                                            *)
(*  1. operators, written with the letters of c2pt_piN_piN.jl                 *)
(*  2. Wick contraction and export      -> piN_contractions.jl                *)
(*  3. comparison with pn_contr1/2 and pn_sign1/2 of c2pt_piN_piN.jl          *)
(*                                                                            *)
(*  Run (UTF-8 is needed for the Greek letters):                             *)
(*    wolframscript -code 'Get["piN.wl", CharacterEncoding -> "UTF8"]'        *)
(* ========================================================================== *)

here = If[$InputFileName =!= "",
  DirectoryName[$InputFileName],
  NotebookDirectory[]
];
Get[FileNameJoin[{here, "..", "DistillWick.wl"}], CharacterEncoding -> "UTF8"];


(* -------------------------------------------------------------------------- *)
(*  1. Operators                                                              *)
(* -------------------------------------------------------------------------- *)
(*  Letters as in pn_contr1[1] of c2pt_piN_piN.jl:                            *)
(*    sink:    proton  Eps[a, b, c], spins α (open), β, γ;  Γ1 on βγ          *)
(*             pi+     DD[d, e],     spins δ, ϵ;            Γ2 on δϵ          *)
(*    source:  proton  Eps[f, g, h], spins ζ (open), η, θ;  Γ1 on ηθ          *)
(*             pi+     DD[i, j],     spins ι, κ;            Γ2 on ικ          *)
(*  The source operators follow the conjugation rule of the md:               *)
(*  fields in reverse order, Gam -> GamBar with the indices swapped.          *)

protonSink = Eps[a, b, c] Gam[1, β, γ] *
  Quark[u, α, a, t1] ** Quark[u, β, b, t1] ** Quark[d, γ, c, t1];

pionSink = DD[d, e] Gam[2, δ, ϵ] *
  AntiQuark[d, δ, d, t1] ** Quark[u, ϵ, e, t1];

protonSource = Eps[f, g, h] GamBar[1, θ, η] *
  AntiQuark[d, θ, h, t0] ** AntiQuark[u, η, g, t0] ** AntiQuark[u, ζ, f, t0];

pionSource = DD[i, j] GamBar[2, ι, κ] *
  AntiQuark[u, ι, i, t0] ** Quark[d, κ, j, t0];

(* O = N pi at the sink; the conjugate reverses the order: Obar = pibar Nbar *)
correlator = protonSink ** pionSink ** pionSource ** protonSource;


(* -------------------------------------------------------------------------- *)
(*  2. Wick contraction and export                                            *)
(* -------------------------------------------------------------------------- *)

terms = WickContract[correlator];

exported = ExportEinsum[terms, {α, ζ, y, z},
  "TimeLabels" -> {t1 -> "sk", t0 -> "so"}
];

WriteJulia[FileNameJoin[{here, "output", "piN_contractions.jl"}], "pn", exported];

Print["Wick terms: ", Length[terms]];
Print[""];
Do[
  Print[entry["Coef"], "   ", entry["String"]],
  {entry, exported}
];


(* -------------------------------------------------------------------------- *)
(*  3. Comparison with c2pt_piN_piN.jl                                        *)
(* -------------------------------------------------------------------------- *)
(*  The order of the tensors does not change an einsum, so every term is      *)
(*  compared as the sorted list of {argument, indices}.                       *)
(*  Source gamma matrices: the production code passes Γ1 = Cγ5 with the       *)
(*  indices (ubar, dbar) = "ηθ"; here GamBar1 has (dbar, ubar) = "θη". For    *)
(*  Cγ5, GamBar1 "θη" is the same tensor as Cγ5 "ηθ" (docs/conventions.md).  *)
(*  The production g5_d at the source is γ5, here GamBar2 = γ4 γ5^† γ4 = -γ5. *)

prodContr1 = {
  "abcy,dey,αιai,βηbg,ϵζef,κθjh,γδcd,fghz,ijz,βγ,δϵ,ηθ,ικ->αζyz",
  "abcy,dey,αηag,βιbi,ϵζef,κθjh,γδcd,fghz,ijz,βγ,δϵ,ηθ,ικ->αζyz",
  "abcy,dey,αιai,βζbf,ϵηeg,κθjh,γδcd,fghz,ijz,βγ,δϵ,ηθ,ικ->αζyz",
  "abcy,dey,αζaf,βιbi,ϵηeg,κθjh,γδcd,fghz,ijz,βγ,δϵ,ηθ,ικ->αζyz",
  "abcy,dey,αηag,βζbf,ϵιei,κθjh,γδcd,fghz,ijz,βγ,δϵ,ηθ,ικ->αζyz",
  "abcy,dey,αζaf,βηbg,ϵιei,κθjh,γδcd,fghz,ijz,βγ,δϵ,ηθ,ικ->αζyz"
};
prodContr2 = {
  "abcy,dey,αιai,βηbg,ϵζef,γθch,κδjd,fghz,ijz,βγ,δϵ,ηθ,ικ->αζyz",
  "abcy,dey,αηag,βιbi,ϵζef,γθch,κδjd,fghz,ijz,βγ,δϵ,ηθ,ικ->αζyz",
  "abcy,dey,αιai,βζbf,ϵηeg,γθch,κδjd,fghz,ijz,βγ,δϵ,ηθ,ικ->αζyz",
  "abcy,dey,αζaf,βιbi,ϵηeg,γθch,κδjd,fghz,ijz,βγ,δϵ,ηθ,ικ->αζyz",
  "abcy,dey,αηag,βζbf,ϵιei,γθch,κδjd,fghz,ijz,βγ,δϵ,ηθ,ικ->αζyz",
  "abcy,dey,αζaf,βηbg,ϵιei,γθch,κδjd,fghz,ijz,βγ,δϵ,ηθ,ικ->αζyz"
};
prodSign1 = {1, -1, -1, 1, 1, -1};
prodSign2 = -prodSign1;

(* production argument names, renamed to the names of the export *)
prodArgs1 = {"vvv_sk", "vdv_sk", "u_sosk", "u_sosk", "u_sosk", "d_soso", "d_sksk",
             "vvv_so", "vdv_so", "Gam1", "Gam2", "GamBar1", "GamBar2"};
prodArgs2 = {"vvv_sk", "vdv_sk", "u_sosk", "u_sosk", "u_sosk", "d_sosk", "d_skso",
             "vvv_so", "vdv_so", "Gam1", "Gam2", "GamBar1", "GamBar2"};


(* sorted list of {argument, indices} of one einsum string *)
tensorSet[string_String, args_List] := Module[{inputs},
  inputs = StringSplit[First[StringSplit[string, "->"]], ","];
  Sort[Transpose[{args, inputs}]]
];

(* production term -> the same form as the export:                           *)
(* the source Γ1 "ηθ" becomes GamBar1 "θη" (indices reversed)                *)
prodTensorSet[string_String, args_List] := Module[{set},
  set = tensorSet[string, args];
  Sort[Replace[set, {"GamBar1", idx_} :> {"GamBar1", StringReverse[idx]}, {1}]]
];

prodTerms = Join[
  Table[{prodTensorSet[prodContr1[[k]], prodArgs1], prodSign1[[k]], "contr1", k}, {k, 6}],
  Table[{prodTensorSet[prodContr2[[k]], prodArgs2], prodSign2[[k]], "contr2", k}, {k, 6}]
];

ourTerms = Table[
  {tensorSet[entry["String"], entry["Args"]], entry["Coef"]},
  {entry, exported}
];


Print[""];
Print["production term   sign   DistillWick coef   ratio"];
ratios = Table[
  Module[{match, ours},
    match = Cases[ourTerms, {prod[[1]], _}];
    If[Length[match] != 1,
      Print[prod[[3]], "[", prod[[4]], "]   no match (", Length[match], " found)"];
      Missing["NoMatch"],
      ours = match[[1, 2]];
      Print[prod[[3]], "[", prod[[4]], "]        ", prod[[2]], "      ", ours,
            "                 ", ours / prod[[2]]];
      ours / prod[[2]]
    ]
  ],
  {prod, prodTerms}
];

Print[""];
Print["matched terms: ", Count[ratios, _Integer], " of ", Length[prodTerms]];
Print["ratios DistillWick / production: ", Union[ratios]];
