(* ::Package:: *)

(* ========================================================================== *)
(*  Tests of DistillWick: the examples of docs/conventions.md               *)
(*                                                                            *)
(*  Run in a terminal:   wolframscript -file tests.wl                         *)
(*  or evaluate this file in a notebook.                                      *)
(* ========================================================================== *)

here = If[$InputFileName =!= "",
  DirectoryName[$InputFileName],
  NotebookDirectory[]
];
Get[FileNameJoin[{here, "DistillWick.wl"}], CharacterEncoding -> "UTF8"];
(* the examples loaded below set their own `here`; the install test needs this one *)
packageDir = here;


(* -------------------------------------------------------------------------- *)
(*  Operators of the md                                                       *)
(* -------------------------------------------------------------------------- *)

(* proton u u Gamma_1 d and its conjugate *)
P[α_, t_] := Eps[a, b, c] Gam[1, β, γ] *
  Quark[u, α, a, t] ** Quark[u, β, b, t] ** Quark[d, γ, c, t];

PBar[α_, t_] := Eps[d, e, f] GamBar[1, ζ, η] *
  AntiQuark[d, ζ, f, t] ** AntiQuark[u, η, e, t] ** AntiQuark[u, α, d, t];

(* pi+ = dbar gamma_5 u and its conjugate *)
Pion[t_] := DD[d, e] Gam[2, ι, κ] *
  AntiQuark[d, ι, d, t] ** Quark[u, κ, e, t];

PionBar[t_] := DD[i, j] GamBar[2, λ, μ] *
  AntiQuark[u, λ, i, t] ** Quark[d, μ, j, t];


(* pi+ pi+ -> pi+ pi+: two meson blocks at each time (each meson in brackets) *)
pipiCorrelator =
  (DD[d, e] Gam[2, ι, κ] AntiQuark[d, ι, d, t1] ** Quark[u, κ, e, t1]) **
  (DD[f, g] Gam[2, ν, ξ] AntiQuark[d, ν, f, t1] ** Quark[u, ξ, g, t1]) **
  (DD[k, l] GamBar[2, ρ, σ] AntiQuark[u, ρ, k, t0] ** Quark[d, σ, l, t0]) **
  (DD[i, j] GamBar[2, λ, μ] AntiQuark[u, λ, i, t0] ** Quark[d, μ, j, t0]);

(* pi0 two-point function: 6 Wick terms, one left for m_u = m_d *)
pi0Sink = (
  DD[d, e] Gam[2, ι, κ] AntiQuark[u, ι, d, t1] ** Quark[u, κ, e, t1] -
  DD[d, e] Gam[2, ι, κ] AntiQuark[d, ι, d, t1] ** Quark[d, κ, e, t1]
)/Sqrt[2];
pi0Source = (
  DD[i, j] GamBar[2, λ, μ] AntiQuark[u, λ, i, t0] ** Quark[u, μ, j, t0] -
  DD[i, j] GamBar[2, λ, μ] AntiQuark[d, λ, i, t0] ** Quark[d, μ, j, t0]
)/Sqrt[2];

exportOptions = {
  "TimeLabels" -> {t1 -> "sk", t0 -> "so"}
};

(* {coef, string} of every exported term, sorted *)
coefAndString[exported_] := Sort[
  Table[{entry["Coef"], entry["String"]}, {entry, exported}]
];


(* pi N -> pi N against c2pt_piN_piN.jl: run examples/piN.wl without its     *)
(* printout. It defines `ratios`: DistillWick coef / pn_sign for each of the  *)
(* 12 production terms (Missing if a term has no match).                     *)
testsDir = here;
Block[{Print = (Null &)},
  Get[FileNameJoin[{testsDir, "examples", "piN.wl"}], CharacterEncoding -> "UTF8"]
];

(* Gamma matrices of the production code (Dirac-Pauli basis,                 *)
(* src/gamma_matrix_DP_cpu.jl), to check how GamBar relates to the matrices  *)
(* passed by the production code                                             *)
(* pi N <-> Delta against c2pt_Delta_piN.jl: defines ratios1 (pi N -> Delta) *)
(* and ratios2 (Delta -> pi N), 6 terms each                                 *)
Block[{Print = (Null &)},
  Get[FileNameJoin[{testsDir, "examples", "Delta_piN.wl"}], CharacterEncoding -> "UTF8"]
];

g1 = {{0, 0, 0, -I}, {0, 0, -I, 0}, {0, I, 0, 0}, {I, 0, 0, 0}};
g2 = {{0, 0, 0, -1}, {0, 0, 1, 0}, {0, 1, 0, 0}, {-1, 0, 0, 0}};
g4 = DiagonalMatrix[{1, 1, -1, -1}];
g5 = {{0, 0, -1, 0}, {0, 0, 0, -1}, {-1, 0, 0, 0}, {0, -1, 0, 0}};
cc  = -g2 . g4;                      (* C = -g2 g4 *)
cg5 = cc . g5;
cgp = cc . ((g1 - I g2) / 2);        (* C gamma_+ of the Delta *)
gamBar[gamma_] := g4 . ConjugateTranspose[gamma] . g4;


(* -------------------------------------------------------------------------- *)
(*  Tests                                                                     *)
(* -------------------------------------------------------------------------- *)

tests = {

  VerificationTest[
    WickContract[Quark[u, α, a, t1] ** AntiQuark[u, η, g, t0]],
    {WickTerm[1, {}, {Prop[u, {α, η}, {a, g}, {t1, t0}]}]},
    TestID -> "one pair, quark first: +1"
  ],

  VerificationTest[
    WickContract[AntiQuark[u, η, g, t0] ** Quark[u, α, a, t1]],
    {WickTerm[-1, {}, {Prop[u, {α, η}, {a, g}, {t1, t0}]}]},
    TestID -> "one pair, antiquark first: -1"
  ],

  VerificationTest[
    WickContract[Quark[u, α, a, t1] ** AntiQuark[d, η, g, t0]],
    {},
    TestID -> "different flavors: no term"
  ],

  VerificationTest[
    Sort[WickContract[P[α, t1] ** PBar[κ, t0]]],
    Sort[{
      WickTerm[1,
        {Eps[a, b, c], Gam[1, β, γ], Eps[d, e, f], GamBar[1, ζ, η]},
        {Prop[u, {α, κ}, {a, d}, {t1, t0}],
         Prop[u, {β, η}, {b, e}, {t1, t0}],
         Prop[d, {γ, ζ}, {c, f}, {t1, t0}]}],
      WickTerm[-1,
        {Eps[a, b, c], Gam[1, β, γ], Eps[d, e, f], GamBar[1, ζ, η]},
        {Prop[u, {α, η}, {a, e}, {t1, t0}],
         Prop[u, {β, κ}, {b, d}, {t1, t0}],
         Prop[d, {γ, ζ}, {c, f}, {t1, t0}]}]
    }],
    TestID -> "proton: direct +1, exchange -1"
  ],

  VerificationTest[
    coefAndString[
      ExportEinsum[WickContract[P[α, t1] ** PBar[κ, t0]], {α, κ, y, z},
        Sequence @@ exportOptions]
    ],
    Sort[{
      { 1, "abcy,ακad,βηbe,γζcf,defz,βγ,ζη->ακyz"},
      {-1, "abcy,αηae,βκbd,γζcf,defz,βγ,ζη->ακyz"}
    }],
    TestID -> "proton: einsum strings"
  ],

  VerificationTest[
    Union[Table[
      entry["Args"],
      {entry, ExportEinsum[WickContract[P[α, t1] ** PBar[κ, t0]], {α, κ, y, z},
            Sequence @@ exportOptions]}
    ]],
    {{"vvv_sk", "u_sosk", "u_sosk", "d_sosk", "vvv_so", "Gam1", "GamBar1"}},
    TestID -> "proton: argument names"
  ],

  VerificationTest[
    WickContract[Pion[t1] ** PionBar[t0]],
    {WickTerm[-1,
      {DD[d, e], Gam[2, ι, κ], DD[i, j], GamBar[2, λ, μ]},
      {Prop[d, {μ, ι}, {j, d}, {t0, t1}],
       Prop[u, {κ, λ}, {e, i}, {t1, t0}]}]},
    TestID -> "pion: one term, -1"
  ],

  VerificationTest[
    ExportEinsum[WickContract[Pion[t1] ** PionBar[t0]], {y, z},
      Sequence @@ exportOptions],
    {<|
      "Coef"     -> -1,
      "String"   -> "dey,μιjd,κλei,ijz,ικ,λμ->yz",
      "Args"     -> {"vdv_sk", "d_skso", "u_sosk", "vdv_so", "Gam2", "GamBar2"},
      "PropArgs" -> {"d_skso", "u_sosk"}
    |>},
    TestID -> "pion: einsum string"
  ],

  VerificationTest[
    WickContract[Gam[1, α, β] Quark[u, α, a, t1] ** AntiQuark[u, α, a, t0]],
    $Failed,
    {WickContract::index},
    TestID -> "error: index three times"
  ],

  VerificationTest[
    WickContract[Quark[u, α, a, t1] ** AntiQuark[u, η, α, t0]],
    $Failed,
    {WickContract::kind},
    TestID -> "error: spin index used as color index"
  ],

  VerificationTest[
    Count[ratios, _Integer],
    12,
    TestID -> "piN: all 12 production terms matched"
  ],

  VerificationTest[
    Union[ratios],
    {-1},
    TestID -> "piN: coef / pn_sign = -1 for every term"
  ],

  VerificationTest[
    {Transpose[gamBar[cg5]] == cg5, gamBar[g5] == -g5},
    {True, True},
    TestID -> "piN: GamBar1^T = C g5 and GamBar2 = -g5 (so the -1 cancels)"
  ],

  VerificationTest[
    {Count[ratios1, _Integer], Count[ratios2, _Integer]},
    {6, 6},
    TestID -> "piN <-> Delta: all 6 + 6 production terms matched"
  ],

  VerificationTest[
    {Union[ratios1], Union[ratios2]},
    {{-1}, {-1}},
    TestID -> "piN <-> Delta: coef / dpn_sign = -1 for every term"
  ],

  VerificationTest[
    Transpose[gamBar[cgp]] == Conjugate[cgp],
    True,
    TestID -> "Delta source: GamBar3^T = conj(C gamma_+) (no sign)"
  ],

  VerificationTest[
    Table[Sort[First[group]["PropArgs"]], {group, GroupTerms[exported]}],
    {
      Sort[{"u_sosk", "u_sosk", "u_sosk", "d_soso", "d_sksk"}],
      Sort[{"u_sosk", "u_sosk", "u_sosk", "d_sosk", "d_skso"}]
    },
    SameTest -> (Sort[#1] === Sort[#2] &),
    TestID -> "piN groups: d inside one time slice / d across (as pn_contr1, pn_contr2)"
  ],

  VerificationTest[
    Table[
      {Length[group], Length[Union[Lookup[group, "Args"]]]},
      {group, GroupTerms[exported]}
    ],
    {{6, 1}, {6, 1}},
    TestID -> "piN groups: 6 terms each, one argument list per group"
  ],

  VerificationTest[
    Sort[Table[
      {tensorSet[entry["String"], entry["Args"]], entry["Coef"]},
      {entry, Flatten[GroupTerms[exported], 1]}
    ]],
    Sort[Table[
      {tensorSet[entry["String"], entry["Args"]], entry["Coef"]},
      {entry, exported}
    ]],
    TestID -> "piN groups: reordering the tensors keeps every term"
  ],

  (* two pi+ at each time: the two meson blocks of one time get numbered names *)
  VerificationTest[
    DeleteDuplicates[Table[
      Sort[Cases[entry["Args"], name_ /; StringStartsQ[name, "vdv"]]],
      {entry, ExportEinsum[
        WickContract[pipiCorrelator],
        {y, z}, Sequence @@ exportOptions]}
    ]],
    {{"vdv_sk1", "vdv_sk2", "vdv_so1", "vdv_so2"}},
    TestID -> "pi+ pi+: two blocks at one time get the names vdv_sk1, vdv_sk2"
  ],

  VerificationTest[
    Sort[Table[
      Sort[Cases[
        Transpose[{
          entry["Args"],
          StringSplit[First[StringSplit[entry["String"], "->"]], ","]
        }],
        {name_, letters_} /; StringStartsQ[name, "vdv"]
      ]],
      {entry, ExportEinsum[
        WickContract[pipiCorrelator],
        {y, z}, Sequence @@ exportOptions]}
    ]][[1]],
    {{"vdv_sk1", "dey"}, {"vdv_sk2", "fgy"}, {"vdv_so1", "ijz"}, {"vdv_so2", "klz"}},
    TestID -> "pi+ pi+: numbering follows the letters (de -> 1, fg -> 2)"
  ],

  VerificationTest[
    MergeIsospin[WickContract[pi0Sink ** pi0Source]],
    {WickTerm[-1, {DD[d, e], Gam[2, ι, κ], DD[i, j], GamBar[2, λ, μ]},
      {Prop[q, {κ, λ}, {e, i}, {t1, t0}], Prop[q, {μ, ι}, {j, d}, {t0, t1}]}]},
    TestID -> "MergeIsospin: pi0, 6 terms -> 1 (disconnected parts cancel)"
  ],

  VerificationTest[
    MergeIsospin[WickContract[Pion[t1] ** PionBar[t0]]],
    MergeIsospin[WickContract[pi0Sink ** pi0Source]],
    TestID -> "MergeIsospin: pi+ and pi0 give the same term (isospin)"
  ],

  (* install.m: a new installation replaces the old one completely *)
  VerificationTest[
    Module[{dir, target, zip, result},
      dir = CreateDirectory[];
      target = FileNameJoin[{dir, "DistillWick"}];
      (* an old installation with a file that the new one does not have *)
      CreateDirectory[target];
      Put["old", FileNameJoin[{target, "old_file.wl"}]];
      (* the package as a zip archive, as GitHub serves it *)
      zip = CreateArchive[FileNameJoin[{packageDir, "DistillWick.wl"}],
        FileNameJoin[{dir, "src.zip"}]];
      Get[FileNameJoin[{packageDir, "install.m"}]];
      InstallDistillWick["Source" -> zip, "InstallDirectory" -> dir];
      result = {
        FileExistsQ[FileNameJoin[{target, "old_file.wl"}]],
        FileExistsQ[FileNameJoin[{target, "DistillWick.wl"}]],
        FileExistsQ[FileNameJoin[{target, "Kernel", "init.m"}]]
      };
      DeleteDirectory[dir, DeleteContents -> True];
      result
    ],
    {False, True, True},
    TestID -> "install.m: replaces the old installation, writes Kernel/init.m"
  ]
};


(* -------------------------------------------------------------------------- *)
(*  Report                                                                    *)
(* -------------------------------------------------------------------------- *)

Do[
  Print[test["Outcome"], "   ", test["TestID"]];
  If[test["Outcome"] =!= "Success",
    Print["    expected: ", test["ExpectedOutput"]];
    Print["    got:      ", test["ActualOutput"]]
  ],
  {test, tests}
];

Print[
  Count[tests, t_ /; t["Outcome"] === "Success"], " of ", Length[tests],
  " tests passed."
];
