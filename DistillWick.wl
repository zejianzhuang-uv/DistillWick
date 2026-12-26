(* ::Package:: *)

(* ========================================================================== *)
(*  DistillWick                                                               *)
(*  Wick contractions of quark fields, exported as OMEinsum strings.          *)
(*  Conventions: docs/conventions.md.                                       *)
(*                                                                            *)
(*  Sections                                                                  *)
(*    1. Expand the input into monomials                                      *)
(*    2. Check the indices of a monomial                                      *)
(*    3. Wick contraction                    -> WickContract, MergeIsospin    *)
(*    4. Einsum strings                      -> ExportEinsum                  *)
(*    5. Groups of terms                     -> GroupWickTerms, GroupTerms    *)
(*    6. Julia file                          -> WriteJulia                    *)
(*    7. Display in notebooks (the data are not changed)                      *)
(*    8. Message shown when the package is loaded                             *)
(* ========================================================================== *)

BeginPackage["DistillWick`"];


(* -------------------------------------------------------------------------- *)
(*  Public symbols                                                            *)
(* -------------------------------------------------------------------------- *)

Quark::usage =
  "Quark[flavor, spin, color, time] is a quark field q.";
AntiQuark::usage =
  "AntiQuark[flavor, spin, color, time] is an antiquark field qbar.";

Gam::usage =
  "Gam[i, s1, s2] is the gamma insertion (Gamma_i)_{s1 s2}.";
GamBar::usage =
  "GamBar[i, s1, s2] is (Gammabar_i)_{s1 s2}, Gammabar = g4 Gamma^dagger g4.";
Eps::usage =
  "Eps[a, b, c] is the Levi-Civita symbol of a baryon (color indices).";
DD::usage =
  "DD[a, b] is the color delta of a meson, indices (antiquark, quark).";

Prop::usage =
  "Prop[flavor, {s_q, s_qbar}, {c_q, c_qbar}, {t_q, t_qbar}] is the \
propagator <q(t_q) qbar(t_qbar)>, q end first, qbar end second.";
WickTerm::usage =
  "WickTerm[coef, factors, props] is one term of a Wick contraction.";

WickContract::usage =
  "WickContract[expr] returns the list of WickTerm of expr.";
ExportEinsum::usage =
  "ExportEinsum[terms, outIndices, \"TimeLabels\" -> {...}] \
turns WickTerms into einsum strings.";
MergeIsospin::usage =
  "MergeIsospin[terms] sets the flavors u and d of all propagators to q (m_u = m_d: \
one light perambulator), adds the terms that become equal and drops those whose \
coefficients add up to zero.";
GroupWickTerms::usage =
  "GroupWickTerms[terms] groups WickTerms by their propagators (flavor and the two \
time slices of every propagator). Returns {key -> {terms...}, ...}.";
GroupTerms::usage =
  "GroupTerms[exported] groups the exported terms by their propagator blocks; \
inside a group all terms have the same argument list.";
DistillForm::usage =
  "DistillForm[entry] shows one exported term (an element of ExportEinsum[...]) in \
distillation form: Phi (= VVV), phi (= VDV), perambulators tau and Gamma matrices.";
DistillTable::usage =
  "DistillTable[exported] shows the exported terms as tables, one per group of \
GroupTerms: the header names each tensor (with its momentum and time slices), \
the rows give the coefficient and the indices of every term.";
WriteJulia::usage =
  "WriteJulia[file, name, exported] writes name_contr1, name_coef1, name_args1, \
... one set per group of GroupTerms.";


(* Error messages *)
WickContract::factor = "Unknown factor `1`.";
WickContract::order =
  "Times contains more than one factor with quark fields: `1`. \
Use ** between them.";
WickContract::symbol = "Index `1` is not a symbol.";
WickContract::index =
  "Index `1` appears `2` times; a summed index must appear twice, \
an open index once.";
WickContract::kind = "Index `1` is used both as a spin and as a color index.";

ExportEinsum::letter = "Index `1` is not a single character.";
ExportEinsum::time = "Time `1` is missing in the option `2`.";
ExportEinsum::reserved =
  "The letters y (sink momentum) and z (source momentum) cannot be used as indices: `1`.";
ExportEinsum::open =
  "Indices that appear once, `1`, must be output indices, and the output \
indices `2` must appear in the input.";

GroupTerms::align = "Cannot align the arguments `1` with `2`.";
WriteJulia::coef = "Cannot write the coefficient `1` in Julia.";


Begin["`Private`"];


(* Stop with an error message; caught at the top of every public function. *)
(* HoldFirst: keep WickContract::index as a name, do not evaluate it.        *)
SetAttributes[fail, HoldFirst];
fail[message_, args___] := (
  Message[message, args];
  Throw[$Failed, "DistillWick"]
);


(* ========================================================================== *)
(*  1. Expand the input into monomials                                        *)
(* ========================================================================== *)
(*  A monomial is   Mono[coef, factors, fields]                               *)
(*    coef      a number                                                      *)
(*    factors   list of Eps, DD, Gam, GamBar                                  *)
(*    fields    list of Quark, AntiQuark, in Grassmann order                  *)

isField[x_]   := MatchQ[x, _Quark | _AntiQuark];
isCNumber[x_] := MatchQ[x, _Eps | _DD | _Gam | _GamBar];
hasFields[x_] := Not[FreeQ[x, _Quark | _AntiQuark]];


multiplyTwo[Mono[c1_, f1_, q1_], Mono[c2_, f2_, q2_]] :=
  Mono[c1 * c2, Join[f1, f2], Join[q1, q2]];


(* Product of several factors; every factor is given as a list of monomials. *)
multiplyAll[monomialLists_List] := Module[{choices},
  choices = Tuples[monomialLists];        (* one monomial from every factor *)
  Table[
    Fold[multiplyTwo, Mono[1, {}, {}], choice],
    {choice, choices}
  ]
];


toMonomials[x_Plus] := Module[{terms},
  terms = List @@ x;
  Flatten[Table[toMonomials[term], {term, terms}], 1]
];

toMonomials[x_NonCommutativeMultiply] := Module[{factors},
  factors = List @@ x;                    (* the order is kept *)
  multiplyAll[Table[toMonomials[factor], {factor, factors}]]
];

toMonomials[x_Times] := Module[{factors},
  factors = List @@ x;                    (* Times sorts its factors *)
  If[Count[factors, _?hasFields] > 1,
    fail[WickContract::order, x]
  ];
  multiplyAll[Table[toMonomials[factor], {factor, factors}]]
];

toMonomials[x_?isField]   := {Mono[1, {}, {x}]};
toMonomials[x_?isCNumber] := {Mono[1, {x}, {}]};
toMonomials[x_?NumericQ]  := {Mono[x, {}, {}]};
toMonomials[x_]           := fail[WickContract::factor, x];


(* ========================================================================== *)
(*  2. Check the indices of a monomial                                        *)
(* ========================================================================== *)
(*  Every index is listed with its kind, "spin" or "color".                   *)
(*  A summed index appears twice, an open index once.                         *)

indicesOf[Quark[_, s_, c_, _]]     := {{s, "spin"}, {c, "color"}};
indicesOf[AntiQuark[_, s_, c_, _]] := {{s, "spin"}, {c, "color"}};
indicesOf[Gam[_, s1_, s2_]]        := {{s1, "spin"}, {s2, "spin"}};
indicesOf[GamBar[_, s1_, s2_]]     := {{s1, "spin"}, {s2, "spin"}};
indicesOf[Eps[a_, b_, c_]]         := {{a, "color"}, {b, "color"}, {c, "color"}};
indicesOf[DD[a_, b_]]              := {{a, "color"}, {b, "color"}};


checkIndices[Mono[_, factors_, fields_]] := Module[
  {all, names, count, kinds},

  all = Flatten[Table[indicesOf[x], {x, Join[factors, fields]}], 1];
  names = DeleteDuplicates[all[[All, 1]]];

  Do[
    If[Not[MatchQ[name, _Symbol]],
      fail[WickContract::symbol, name]
    ];

    count = Count[all[[All, 1]], name];
    If[count > 2,
      fail[WickContract::index, name, count]
    ];

    kinds = DeleteDuplicates[Cases[all, {name, kind_} :> kind]];
    If[Length[kinds] > 1,
      fail[WickContract::kind, name]
    ],

    {name, names}
  ]
];


(* ========================================================================== *)
(*  3. Wick contraction                                                       *)
(* ========================================================================== *)

(* All ways to pair the quarks of one flavor with its antiquarks.            *)
(* A pairing is a list of {quark position, antiquark position},              *)
(* ordered by the quark position. Unequal numbers: no pairing, {}.           *)
pairingsOfFlavor[fields_List, flavor_] := Module[{quarkPos, antiPos},
  quarkPos = Flatten[Position[fields, Quark[flavor, ___], {1}]];
  antiPos  = Flatten[Position[fields, AntiQuark[flavor, ___], {1}]];

  If[Length[quarkPos] != Length[antiPos],
    {},
    Table[
      Transpose[{quarkPos, perm}],
      {perm, Permutations[antiPos]}
    ]
  ]
];


(* The propagator <q qbar> of one pair, q end first. *)
propOfPair[fields_List, {qPos_, aPos_}] := Module[{q, qbar},
  q    = fields[[qPos]];          (* Quark[flavor, spin, color, time]     *)
  qbar = fields[[aPos]];          (* AntiQuark[flavor, spin, color, time] *)
  Prop[
    q[[1]],
    {q[[2]], qbar[[2]]},
    {q[[3]], qbar[[3]]},
    {q[[4]], qbar[[4]]}
  ]
];


(* All Wick terms of one monomial.                                           *)
(* Sign: parity of the positions q1 qbar1 q2 qbar2 ... of the pairs,         *)
(* i.e. the sign of moving every antiquark to the right of its quark.        *)
contractMonomial[Mono[coef_, factors_, fields_]] := Module[
  {flavors, pairingsPerFlavor, pairing, sign, props},

  flavors = DeleteDuplicates[fields[[All, 1]]];     (* first appearance *)
  pairingsPerFlavor = Table[pairingsOfFlavor[fields, f], {f, flavors}];

  If[MemberQ[pairingsPerFlavor, {}],
    {},                                   (* some flavor cannot be paired *)
    Table[
      pairing = Flatten[choice, 1];       (* all pairs, flavor by flavor *)
      sign    = Signature[Flatten[pairing]];
      props   = Table[propOfPair[fields, pair], {pair, pairing}];
      WickTerm[sign * coef, factors, props],
      {choice, Tuples[pairingsPerFlavor]}
    ]
  ]
];


WickContract[expr_] := Catch[
  Module[{monomials},
    monomials = toMonomials[expr];
    Do[checkIndices[m], {m, monomials}];
    Flatten[Table[contractMonomial[m], {m, monomials}], 1]
  ],
  "DistillWick"
];


(* -------------------------------------------------------------------------- *)
(*  MergeIsospin: m_u = m_d                                                   *)
(* -------------------------------------------------------------------------- *)
(*  With m_u = m_d the u and d perambulators are the same array. Two terms     *)
(*  that differ only in the flavor of some propagators (same factors, same     *)
(*  indices everywhere) are then the same number: their coefficients are       *)
(*  added. Terms with total coefficient 0 are dropped.                         *)

(* compared by name: the user's u, d live in the user's context, not here *)
lightFlavor[Prop[f_, spins_, colors_, times_]] :=
  Prop[If[MemberQ[{"u", "d"}, ToString[f]], Symbol["q"], f], spins, colors, times];

(* the term without its coefficient, with u, d -> q *)
isospinKey[WickTerm[_, factors_, props_]] :=
  {factors, Sort[Table[lightFlavor[p], {p, props}]]};

MergeIsospin[terms_List] := Module[{sameTerms, key, total, merged},

  (* lists of terms with the same key, in order of first appearance *)
  sameTerms = GatherBy[terms, isospinKey];

  merged = Table[
    key   = isospinKey[First[group]];
    total = Together[Total[Table[term[[1]], {term, group}]]];
    WickTerm[total, key[[1]], key[[2]]],
    {group, sameTerms}
  ];

  Cases[merged, WickTerm[c_, _, _] /; c =!= 0]
];


(* ========================================================================== *)
(*  4. Einsum strings                                                         *)
(* ========================================================================== *)
(*  Every tensor of a term becomes                                            *)
(*    <| "Indices" -> "abcy", "Arg" -> "vvv_sk" |>                            *)
(*  Order in the string: blocks at the sink time, propagators, other blocks,  *)
(*  gamma matrices. The sink time is the time labelled "sk".                  *)
(*  Momentum letters: y at the sink, z at the source. A block gets its letter *)
(*  only if that letter is among the output indices (Delta at P = 0: none).   *)

Options[ExportEinsum] = {
  "TimeLabels" -> {}           (* e.g. {t1 -> "sk", t0 -> "so"} *)
};


letter[index_] := Module[{s},
  s = ToString[index];
  If[StringLength[s] != 1,
    fail[ExportEinsum::letter, index]
  ];
  s
];

letters[indices_List] := StringJoin[Table[letter[i], {i, indices}]];


(* Value of a time slice in "TimeLabels". *)
lookupTime[time_, rules_List, optionName_String] := Module[{value},
  value = Replace[time, rules];
  If[value === time,
    fail[ExportEinsum::time, time, optionName]
  ];
  value
];


(* Time slice of a color index, read from the propagator that carries it. *)
timeOfColor[color_, props_List] := Module[{atSink, atSource},
  atSink   = Cases[props, Prop[_, _, {color, _}, {t_, _}] :> t];
  atSource = Cases[props, Prop[_, _, {_, color}, {_, t_}] :> t];
  First[Join[atSink, atSource]]
];


(* Eps -> VVV block, DD -> VDV block *)
blockTensor[block_, props_List, outChars_List, labels_List] := Module[
  {indices, name, time, label, momentumLetter},

  indices = List @@ block;
  name    = If[Head[block] === Eps, "vvv", "vdv"];
  time    = timeOfColor[First[indices], props];
  label   = lookupTime[time, labels, "TimeLabels"];

  (* y at the sink, z at the source, only if it is an output index *)
  momentumLetter = Which[
    label === "sk" && MemberQ[outChars, "y"], "y",
    label === "so" && MemberQ[outChars, "z"], "z",
    True, ""
  ];

  <|
    "Indices" -> letters[indices] <> momentumLetter,
    "Arg"     -> name <> "_" <> label,
    "Time"    -> time
  |>
];


(* Two or more blocks with the same name (e.g. the two pions of sigma at the *)
(* sink, both vdv_sk) get a number: vdv_sk1, vdv_sk2, in alphabetical order  *)
(* of their letters, so that every term uses the same numbering.             *)
numberSameBlocks[blocks_List] := Module[{names, repeated, sameName, sortedLetters},
  names    = Lookup[blocks, "Arg"];
  repeated = Cases[Tally[names], {name_, count_} /; count > 1 :> name];
  Table[
    If[MemberQ[repeated, block["Arg"]],
      sameName      = Cases[blocks, other_ /; other["Arg"] === block["Arg"]];
      sortedLetters = Sort[Lookup[sameName, "Indices"]];
      Append[block, "Arg" -> block["Arg"] <>
        ToString[First[Flatten[Position[sortedLetters, block["Indices"]]]]]],
      block
    ],
    {block, blocks}
  ]
];


(* Prop -> perambulator block; name: flavor_ + source label + sink label *)
propTensor[prop_Prop, labels_List] := Module[
  {flavor, sSink, sSrc, cSink, cSrc, tSink, tSrc},

  {flavor, {sSink, sSrc}, {cSink, cSrc}, {tSink, tSrc}} = List @@ prop;

  <|
    "Indices" -> letters[{sSink, sSrc, cSink, cSrc}],
    "Arg"     -> ToString[flavor] <> "_" <>
                 lookupTime[tSrc, labels, "TimeLabels"] <>
                 lookupTime[tSink, labels, "TimeLabels"]
  |>
];


(* Gam[i, s1, s2] -> "Gam" <> i, GamBar[i, s1, s2] -> "GamBar" <> i *)
gammaTensor[gamma_] := Module[{name},
  name = If[Head[gamma] === Gam, "Gam", "GamBar"];
  <|
    "Indices" -> letters[{gamma[[2]], gamma[[3]]}],
    "Arg"     -> name <> ToString[gamma[[1]]]
  |>
];


(* Indices that appear once must be output indices; output indices must     *)
(* appear in the input. (A momentum letter may appear more than twice.)      *)
checkOutput[indexStrings_List, outIndices_List] := Module[
  {inputChars, onceChars, outChars},

  inputChars = Characters[StringJoin[indexStrings]];
  onceChars  = Cases[Tally[inputChars], {ch_, 1} :> ch];
  outChars   = Characters[letters[outIndices]];

  If[Not[SubsetQ[outChars, onceChars]] || Not[SubsetQ[inputChars, outChars]],
    fail[ExportEinsum::open, onceChars, outChars]
  ]
];


exportTerm[WickTerm[coef_, factors_, props_], outIndices_List,
           labels_List] := Module[
  {sinkTime, outChars, usedChars, blocks, sinkBlocks, otherBlocks, propTensors,
   gammas, tensors, indexStrings, string},

  sinkTime = First[Cases[labels, Rule[t_, "sk"] :> t]];
  outChars = Characters[letters[outIndices]];

  (* y and z are reserved for the momenta *)
  usedChars = Characters[StringJoin[Table[ToString[i],
    {i, Level[{factors, props}, {-1}]}]]];
  If[MemberQ[usedChars, "y"] || MemberQ[usedChars, "z"],
    fail[ExportEinsum::reserved, Intersection[usedChars, {"y", "z"}]]
  ];

  blocks = Table[
    blockTensor[b, props, outChars, labels],
    {b, Cases[factors, _Eps | _DD]}
  ];
  blocks = numberSameBlocks[blocks];
  sinkBlocks  = Cases[blocks, b_ /; b["Time"] === sinkTime];
  otherBlocks = Cases[blocks, b_ /; b["Time"] =!= sinkTime];

  propTensors = Table[propTensor[p, labels], {p, props}];
  gammas      = Table[gammaTensor[g], {g, Cases[factors, _Gam | _GamBar]}];

  tensors      = Join[sinkBlocks, propTensors, otherBlocks, gammas];
  indexStrings = Lookup[tensors, "Indices"];
  checkOutput[indexStrings, outIndices];

  string = StringRiffle[indexStrings, ","] <> "->" <> letters[outIndices];

  <|
    "Coef"     -> coef,
    "String"   -> string,
    "Args"     -> Lookup[tensors, "Arg"],
    "PropArgs" -> Lookup[propTensors, "Arg"]       (* used by GroupTerms *)
  |>
];


ExportEinsum[terms_List, outIndices_List, OptionsPattern[]] := Catch[
  Module[{labels},
    labels = OptionValue["TimeLabels"];
    Table[
      exportTerm[term, outIndices, labels],
      {term, terms}
    ]
  ],
  "DistillWick"
];


(* ========================================================================== *)
(*  5. Groups of terms                                                        *)
(* ========================================================================== *)
(*  Terms that use the same propagator blocks (e.g. u_sosk, u_sosk, u_sosk,   *)
(*  d_soso, d_sksk) form one group. Inside a group the tensors of every term  *)
(*  are reordered so that all terms have the argument list of the first term; *)
(*  the order of the tensors does not change an einsum.                       *)

(* "in1,in2,...->out"  ->  {{"in1", "in2", ...}, "out"} *)
splitEinsum[string_String] := Module[{parts},
  parts = StringSplit[string, "->"];
  {StringSplit[parts[[1]], ","], parts[[2]]}
];


(* Reorder the tensors of one term so that its arguments follow `reference`. *)
(* Equal argument names are the same array, so any of them may be taken.     *)
alignEntry[entry_, reference_List] := Module[
  {args, inputs, output, order, free, pos},

  args = entry["Args"];
  {inputs, output} = splitEinsum[entry["String"]];
  If[Sort[args] =!= Sort[reference],
    fail[GroupTerms::align, args, reference]
  ];

  order = {};
  Do[
    free = Complement[Flatten[Position[args, name, {1}]], order];
    pos  = First[free];
    AppendTo[order, pos],
    {name, reference}
  ];

  <|
    "Coef"     -> entry["Coef"],
    "String"   -> StringRiffle[inputs[[order]], ","] <> "->" <> output,
    "Args"     -> reference,
    "PropArgs" -> entry["PropArgs"]
  |>
];


(* Type of one WickTerm: the sorted list of {flavor, time of q, time of qbar}  *)
(* of its propagators, e.g. {{d, t0, t0}, {d, t1, t1}, {u, t1, t0}, ...}.     *)
propagatorType[WickTerm[_, _, props_]] := Sort[
  Table[{p[[1]], p[[4, 1]], p[[4, 2]]}, {p, props}]
];

GroupWickTerms[terms_List] := Module[{keys},
  keys = DeleteDuplicates[Table[propagatorType[term], {term, terms}]];
  Table[
    key -> Cases[terms, term_ /; propagatorType[term] === key],
    {key, keys}
  ]
];


GroupTerms[exported_List] := Catch[
  Module[{keys, members, reference},

    (* one key per group: the sorted propagator blocks, in order of appearance *)
    keys = DeleteDuplicates[
      Table[Sort[entry["PropArgs"]], {entry, exported}]
    ];

    Table[
      members   = Cases[exported, entry_ /; Sort[entry["PropArgs"]] === key];
      reference = First[members]["Args"];
      Table[alignEntry[entry, reference], {entry, members}],
      {key, keys}
    ]
  ],
  "DistillWick"
];


(* ========================================================================== *)
(*  6. Julia file                                                             *)
(* ========================================================================== *)
(*  One set of constants per group of GroupTerms:                             *)
(*                                                                            *)
(*  # Generated by DistillWick on 2026-12-11. Do not edit.                    *)
(*                                                                            *)
(*  # group 1: u_sosk, u_sosk, u_sosk, d_soso, d_sksk                         *)
(*  const pn_contr1 = (                                                       *)
(*      "abcy,dey,...->αζyz",                                                 *)
(*  )                                                                         *)
(*  const pn_coef1 = (-1, 1, ...,)                                            *)
(*  const pn_args1 = (:vvv_sk, :vdv_sk, :u_sosk, ...,)                        *)

juliaNumber[c_] := Which[
  IntegerQ[c],
    ToString[c],
  Head[c] === Rational,
    ToString[Numerator[c]] <> "/" <> ToString[Denominator[c]],      (* e.g. -1/6 *)
  NumericQ[c] && Im[c] == 0,
    ToString[N[c], CForm],
  True,
    fail[WriteJulia::coef, c]
];


(* Julia lines of one group; n is the group number *)
groupLines[name_String, n_Integer, group_List] := Module[
  {contr, coef, args, strings, coefs, argNames},

  contr = name <> "_contr" <> ToString[n];      (* e.g. pn_contr1 *)
  coef  = name <> "_coef"  <> ToString[n];
  args  = name <> "_args"  <> ToString[n];

  strings  = Table["    \"" <> entry["String"] <> "\",", {entry, group}];
  coefs    = Table[juliaNumber[entry["Coef"]], {entry, group}];
  argNames = Table[":" <> a, {a, First[group]["Args"]}];

  Join[
    {"# group " <> ToString[n] <> ": " <> StringRiffle[First[group]["PropArgs"], ", "]},
    {"const " <> contr <> " = ("},
    strings,
    {")"},
    {"const " <> coef <> " = (" <> StringRiffle[coefs, ", "] <> ",)"},
    {"const " <> args <> " = (" <> StringRiffle[argNames, ", "] <> ",)"},
    {""}
  ]
];


WriteJulia[file_String, name_String, exported_List] := Catch[
  Module[{date, groups, lines},

    date   = DateString[{"Year", "-", "Month", "-", "Day"}];
    groups = GroupTerms[exported];
    If[groups === $Failed, Throw[$Failed, "DistillWick"]];

    lines = Join[
      {"# Generated by DistillWick on " <> date <> ". Do not edit.", ""},
      Flatten[Table[groupLines[name, n, groups[[n]]], {n, Length[groups]}]]
    ];

    Export[file, StringRiffle[lines, "\n"], "Text",
      CharacterEncoding -> "UTF8"];
    file
  ],
  "DistillWick"
];


(* ========================================================================== *)
(*  7. Display in notebooks                                                   *)
(* ========================================================================== *)
(*  Only the notebook display changes (StandardForm, TraditionalForm); the    *)
(*  expressions, InputForm and the terminal output stay as they are.          *)
(*  Interpretation keeps copy and paste of a displayed term working.          *)
(*                                                                            *)
(*    Prop[u, {α, κ}, {a, d}, {t1, t0}]   ->   S^{u, ad}_{ακ}(t1<-t0)           *)
(*    Quark[u, α, a, t]                   ->   u^a_α(t),  AntiQuark: ubar      *)
(*    Eps[a, b, c], DD[d, e]              ->   ε_abc, δ_de                     *)
(*    Gam[1, β, γ], GamBar[1, ζ, η]       ->   (Γ1)_βγ, (Γbar1)_ζη             *)
(*    WickTerm[coef, factors, props]      ->   coef ε ... Γ ... S S S          *)

indexRow[indices__] := Row[{indices}];

displayOf[Prop[f_, {sSink_, sSrc_}, {cSink_, cSrc_}, {tSink_, tSrc_}]] := Row[{
  Subsuperscript["S", indexRow[sSink, sSrc], Row[{f, ",", cSink, cSrc}]],
  "(", tSink, "\[LeftArrow]", tSrc, ")"          (* sink <- source *)
}];

displayOf[Quark[f_, s_, c_, t_]] :=
  Row[{Subsuperscript[f, s, c], "(", t, ")"}];
displayOf[AntiQuark[f_, s_, c_, t_]] :=
  Row[{Subsuperscript[OverBar[f], s, c], "(", t, ")"}];

displayOf[Eps[a_, b_, c_]] := Subscript["ε", indexRow[a, b, c]];
displayOf[DD[a_, b_]]      := Subscript["δ", indexRow[a, b]];

displayOf[Gam[i_, s1_, s2_]] :=
  Subscript[Row[{"(", Subscript["Γ", i], ")"}], indexRow[s1, s2]];
displayOf[GamBar[i_, s1_, s2_]] :=
  Subscript[Row[{"(", Subscript["\:0393\:0304", i], ")"}], indexRow[s1, s2]];  (* Γ̄ *)

(* the coefficient with its sign, e.g. +1, -1, +1/2 *)
displayOf[WickTerm[coef_, factors_List, props_List]] := Module[{sign},
  sign = If[NumericQ[coef] && coef > 0, "+", ""];
  Row[Join[{Row[{sign, coef}]}, factors, props], " "]
];


Do[
  With[{head = head, form = form},
    MakeBoxes[x_head, form] := ToBoxes[Interpretation[displayOf[x], x], form]
  ],
  {head, {Prop, Quark, AntiQuark, Eps, DD, Gam, GamBar, WickTerm}},
  {form, {StandardForm, TraditionalForm}}
];


(* -------------------------------------------------------------------------- *)
(*  DistillForm: one exported term in distillation form                       *)
(* -------------------------------------------------------------------------- *)
(*    vvv_sk  abcy    ->  Φ^{abc}_y(t_sk)           vvv_so: Φ^{fgh*}_z        *)
(*    vdv_sk  dey     ->  φ^{de}_y(t_sk)            vdv_so: φ^{ij†}_z         *)
(*    u_sosk  αιai    ->  tau^u_{αι, ai}(t_sk <- t_so)                        *)
(*    Gam1    βγ      ->  (Γ1)_βγ,   GamBar1: (Γbar1)                         *)

timeOf[label_String] := Subscript["t", label];

(* the four letters of a block or perambulator, from its einsum indices *)
blockForm[symbol_, mark_, letters_List, time_] := Module[{eigen, momentum},
  eigen    = Most[letters];
  momentum = Last[letters];
  Row[{
    Subsuperscript[symbol, momentum, Row[Append[eigen, mark]]],
    "(", time, ")"
  }]
];

(* a block without a momentum index, e.g. the Delta at P = 0: abc *)
blockFormNoMomentum[symbol_, mark_, letters_List, time_] := Row[{
  Superscript[symbol, Row[Append[letters, mark]]], "(", time, ")"
}];

tensorForm[name_String, indices_String] := Module[
  {letters, parts, flavor, timeLabels},
  letters = Characters[indices];
  parts   = StringSplit[name, "_"];
  Which[
    (* baryon block: 3 eigenvector letters (+ momentum) *)
    parts[[1]] === "vvv",
      If[Length[letters] === 4,
        blockForm["\[CapitalPhi]", If[parts[[2]] === "so", "*", ""], letters,
          timeOf[parts[[2]]]],
        blockFormNoMomentum["\[CapitalPhi]", If[parts[[2]] === "so", "*", ""], letters,
          timeOf[parts[[2]]]]
      ],
    (* meson block: 2 eigenvector letters (+ momentum) *)
    parts[[1]] === "vdv",
      If[Length[letters] === 3,
        blockForm["\[Phi]", If[parts[[2]] === "so", "\[Dagger]", ""], letters,
          timeOf[parts[[2]]]],
        blockFormNoMomentum["\[Phi]", If[parts[[2]] === "so", "\[Dagger]", ""], letters,
          timeOf[parts[[2]]]]
      ],
    (* gamma matrices *)
    StringStartsQ[name, "GamBar"],
      Subscript[Row[{"(", Subscript["\:0393\:0304", StringDrop[name, 6]], ")"}],
        Apply[indexRow, letters]],
    StringStartsQ[name, "Gam"],
      Subscript[Row[{"(", Subscript["\[CapitalGamma]", StringDrop[name, 3]], ")"}],
        Apply[indexRow, letters]],
    (* perambulator: flavor_<source label><sink label>, e.g. u_sosk *)
    Length[parts] === 2 && StringLength[parts[[2]]] === 4,
      flavor     = parts[[1]];
      timeLabels = {StringTake[parts[[2]], 2], StringTake[parts[[2]], -2]};
      Row[{
        Subsuperscript["\[Tau]",
          Row[{letters[[1]], letters[[2]], ",", letters[[3]], letters[[4]]}], flavor],
        "(", timeOf[timeLabels[[2]]], "\[LeftArrow]", timeOf[timeLabels[[1]]], ")"
      }],
    True,
      Row[{name, "[", indices, "]"}]
  ]
];

DistillForm[entry_Association] := Module[{lhs, indexList, sign, factors},
  lhs       = First[StringSplit[entry["String"], "->"]];
  indexList = StringSplit[lhs, ","];
  factors   = Table[
    tensorForm[entry["Args"][[n]], indexList[[n]]],
    {n, Length[indexList]}
  ];
  sign = If[NumericQ[entry["Coef"]] && entry["Coef"] > 0, "+", ""];
  Row[Prepend[factors, Row[{sign, entry["Coef"]}]], " "]
];



(* -------------------------------------------------------------------------- *)
(*  DistillTable: one table per group; repeated information in the header     *)
(* -------------------------------------------------------------------------- *)
(*   coef | Φ_y(t_sk)   | φ_y(t_sk)   | τ^u(t_sk<-t_so) | ... | Γ1 | ...       *)
(*   -1   |    abc      |     de      |     αι ai       | ... | βγ | ...       *)

(* header of one column: symbol, momentum letter, time slices *)
columnHeader[name_String, indices_String] := Module[{parts, letters, momentum},
  parts   = StringSplit[name, "_"];
  letters = Characters[indices];
  Which[
    parts[[1]] === "vvv" || parts[[1]] === "vdv",
      momentum = If[
        (parts[[1]] === "vvv" && Length[letters] === 4) ||
        (parts[[1]] === "vdv" && Length[letters] === 3),
        Last[letters], ""];
      Row[{
        Subsuperscript[
          If[parts[[1]] === "vvv", "\[CapitalPhi]", "\[Phi]"],   (* VVV: Φ, VDV: φ *)
          momentum,
          Which[parts[[2]] === "so" && parts[[1]] === "vvv", "*",
                parts[[2]] === "so", "\[Dagger]",
                True, ""]],
        "(", timeOf[parts[[2]]], ")"
      }],
    StringStartsQ[name, "GamBar"],
      Subscript["\:0393\:0304", StringDrop[name, 6]],
    StringStartsQ[name, "Gam"],
      Subscript["\[CapitalGamma]", StringDrop[name, 3]],
    True,
      Row[{
        Superscript["\[Tau]", parts[[1]]],
        "(", timeOf[StringTake[parts[[2]], -2]], "\[LeftArrow]",
        timeOf[StringTake[parts[[2]], 2]], ")"
      }]
  ]
];

(* cell of one column: the indices only *)
columnCell[name_String, indices_String] := Module[{letters, parts},
  letters = Characters[indices];
  parts   = StringSplit[name, "_"];
  Which[
    parts[[1]] === "vvv",
      StringJoin[Take[letters, 3]],
    parts[[1]] === "vdv",
      StringJoin[Take[letters, 2]],
    StringStartsQ[name, "Gam"],
      StringJoin[letters],
    True,                                        (* perambulator: spin | eigen *)
      Row[{StringJoin[Take[letters, 2]], "  ", StringJoin[Take[letters, -2]]}]
  ]
];

groupTable[group_List] := Module[{first, lhs, indexList, header, rows},
  first     = First[group];
  indexList = StringSplit[First[StringSplit[first["String"], "->"]], ","];
  header = Prepend[
    Table[
      Style[columnHeader[first["Args"][[n]], indexList[[n]]], LineBreakWithin -> False],
      {n, Length[indexList]}
    ],
    "coef"
  ];
  rows = Table[
    lhs = StringSplit[First[StringSplit[entry["String"], "->"]], ","];
    Prepend[
      Table[columnCell[entry["Args"][[n]], lhs[[n]]], {n, Length[lhs]}],
      If[entry["Coef"] > 0, Row[{"+", entry["Coef"]}], entry["Coef"]]
    ],
    {entry, group}
  ];
  Grid[Prepend[rows, header],
    Frame -> All, FrameStyle -> GrayLevel[0.8],
    Background -> {None, {RGBColor[0.92, 0.95, 1.0]}},
    Alignment -> Center, Spacings -> {1.2, 0.8}
  ]
];

DistillTable[exported_List] := Module[{groups},
  groups = GroupTerms[exported];
  Column[
    Table[
      Column[{Style[Row[{"group ", n}], Bold], groupTable[groups[[n]]]}],
      {n, Length[groups]}
    ],
    Spacings -> 2
  ]
];



(* ========================================================================== *)
(*  8. Message shown when the package is loaded                               *)
(*     Turn it off with  $DistillWickStartupMessages = False  before loading. *)
(* ========================================================================== *)

pageURL = "https://zejianzhuang-uv.github.io/DistillWick/docs/";
codeURL = "https://github.com/zejianzhuang-uv/DistillWick";

(* links can be clicked in a notebook; a terminal shows the plain address *)
link[url_String] := If[TrueQ[$Notebooks], Hyperlink[url], url];

printStartupMessage[] := (
  Print[
    Style["DistillWick", Bold],
    " loaded: Wick contractions for distillation, exported as einsum strings."
  ];
  Print["Documentation and examples: ", link[pageURL]];
  Print["If you use DistillWick in your research, please cite"];
  Print[
    " \[Bullet] Z. Zhuang, DistillWick: Wick contractions for distillation, ",
    "exported as einsum strings (2026), ", link[codeURL]
  ];
);

If[Global`$DistillWickStartupMessages =!= False, printStartupMessage[]];


End[];
EndPackage[];
