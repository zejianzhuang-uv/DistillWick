---
name: distillwick
description: >-
  How to USE the DistillWick Mathematica package: Wick contractions of hadron
  operators (quark fields, gamma insertions, Levi-Civita, color delta), exported
  as einsum strings over distillation blocks (VVV, VDV), perambulators and Gamma
  matrices, written to a Julia file. Use when writing or editing Wolfram Language
  code that calls `Quark`, `AntiQuark`, `**`, `Gam`, `GamBar`, `Eps`, `DD`,
  `WickContract`, `MergeIsospin`, `ExportEinsum`, `GroupTerms`, `WriteJulia`,
  `DistillTable`; when building a lattice QCD correlator (πN, πΔ, ππN, σN, πππ,
  baryons, mesons) with distillation; or when reading the exported
  `*_contr1` / `*_coef1` / `*_args1` Julia constants in OMEinsum.jl or opt_einsum
  code. Covers operator input rules, signs, index rules, the y/z momentum letters
  and the error messages, so the API is recalled, not guessed.
---

# DistillWick: usage quick reference

DistillWick contracts quark fields symbolically and writes each Wick term as an
einsum string. It does **not** project operators onto lattice irreps (use the
companion package DistillIrrep for that) and it does **not** load data or run the
contraction: that is the user's Julia/Python code.

Pipeline (each step is one function; display functions never change data):

```
operators --WickContract--> WickTerm list --MergeIsospin (optional, m_u = m_d)-->
  --ExportEinsum--> list of <|"Coef", "String", "Args"|> --WriteJulia--> file.jl
```

## Loading

```mathematica
<<DistillWick`                                   (* after InstallDistillWick[] *)
Get["/path/to/DistillWick/DistillWick.wl", CharacterEncoding -> "UTF8"]   (* no install *)
```

Always read `.wl` files with `CharacterEncoding -> "UTF8"`: the index letters are Greek.

## Writing operators

| Object | Input | Meaning |
|---|---|---|
| quark | `Quark[flavor, spin, color, time]` | q, e.g. `Quark[u, α, a, t1]` |
| antiquark | `AntiQuark[flavor, spin, color, time]` | q̄ = q†γ4 |
| Grassmann product | `**` | keeps the field order (this fixes the sign) |
| gamma insertion | `Gam[i, s1, s2]` | (Γ_i)_{s1 s2}, symbolic, values given at run time |
| conjugate insertion | `GamBar[i, s1, s2]` | γ4 Γ_i† γ4 |
| baryon color | `Eps[a, b, c]` | Levi-Civita symbol |
| meson color | `DD[a, b]` | color delta, indices **(antiquark, quark)** |

Proton and its conjugate (from the README; the conjugate reverses the field order
and uses `GamBar` with the two indices swapped):

```mathematica
protonSink   = Eps[a, b, c] Gam[1, β, γ] *
  Quark[u, α, a, t1] ** Quark[u, β, b, t1] ** Quark[d, γ, c, t1];
protonSource = Eps[d, e, f] GamBar[1, ζ, η] *
  AntiQuark[d, ζ, f, t0] ** AntiQuark[u, η, e, t0] ** AntiQuark[u, κ, d, t0];

(* pion pi+ = dbar g5 u at the sink, its conjugate at the source *)
pionSink   = DD[d, e] Gam[2, δ, ϵ] AntiQuark[d, δ, d, t1] ** Quark[u, ϵ, e, t1];
pionSource = DD[i, j] GamBar[2, ι, κ] AntiQuark[u, ι, i, t0] ** Quark[d, κ, j, t0];
```

A correlator is the `**` product of all operators, sink first:
`WickContract[protonSink ** pionSink ** pionSource ** protonSource]`.

### Rules that cause most mistakes

- **Each hadron in its own `Times` term, joined by `**`.** Writing two hadrons'
  fields in one `Times` gives `WickContract::order` ("Times contains more than one
  factor with quark fields"). Put each hadron in brackets or in its own variable.
- **Every index is named by you, and never renamed.** A summed index appears
  exactly twice in the whole correlator, an open index exactly once
  (`WickContract::index`). Use different dummy names in every operator.
- **An index is either spin or color, not both** (`WickContract::kind`).
- **Every index must be a single character** for the export
  (`ExportEinsum::letter`): `α`, `a`, not `a1` or `alpha`.
- **`y` and `z` are reserved** for the sink and source momentum
  (`ExportEinsum::reserved`). Never use them as spin or color indices.
- **Do not use built-in names:** `Gam` not `Gamma`, `DD` not `KroneckerDelta`,
  no operator called `Pi` or `N`. Do not use an index name (`a`, `α`, …) as a
  `Table` iterator or local variable; indices are global symbols.
- Times are arbitrary symbols (`t1`, `t0`), mapped to labels at export.

## Contracting and merging

```mathematica
terms = WickContract[corr];   (* {WickTerm[coef, {c-number factors}, {Prop[...], ...}], ...} *)
Length[terms]                 (* πN→πN: 12, π+π+π+: 36, σN→σN: 6624 *)
```

- One `WickTerm` per pairing; nothing merged or dropped. `{}` means no
  flavor-conserving pairing exists.
- Propagator: `Prop[f, {s_q, s_qbar}, {c_q, c_qbar}, {t_q, t_qbar}]`
  = ⟨q(t_q) q̄(t_qbar)⟩, **q end first, q̄ end second, everywhere**. The q end is
  where the quark line ends: the sink for `u_sosk`, the source for `d_skso`.
- Perambulator array: `peram[s_q, s_qbar, ev_q, ev_qbar, tq_idx, tqbar_idx]` with
  `t_idx = t + 1` (time slices start from 0). So `u_sosk = peram[:, :, :, :, tsk_idx,
  tso_idx]` and `d_skso = peram[:, :, :, :, tso_idx, tsk_idx]`.
- `MergeIsospin[terms]`: sets u, d → q (one light perambulator), adds terms that
  become identical, drops zeros (σN: 6624 → 1378). Do it before `ExportEinsum`.
- `GroupWickTerms[terms]`: `{key -> {terms...}}` grouped by flavor and time slices
  of the propagators (for inspection).

## Export

```mathematica
exported = ExportEinsum[terms, {α, κ, y, z},
  "TimeLabels" -> {t1 -> "sk", t0 -> "so"}];
exported[[1]]
(* <|"Coef" -> -1, "String" -> "abcy,αηae,βκbd,γζcf,defz,βγ,ζη->ακyz",
     "Args" -> {"vvv_sk", "u_sosk", "u_sosk", "d_sosk", "vvv_so", "Gam1", "GamBar1"},
     "PropArgs" -> {"u_sosk", "u_sosk", "d_sosk"}|> *)
WriteJulia["proton_contractions.jl", "proton", exported];
```

- Second argument: the output indices, in the order of the result array. Every
  index that appears once must be listed, and every listed index must appear
  (`ExportEinsum::open`).
- `"TimeLabels"` must name every time used (`ExportEinsum::time`); the sink is
  `"sk"`, the source `"so"`.
- A block gets the momentum letter `y` (sink) / `z` (source) **only if that letter
  is among the output indices**. Δ at P = 0: output `{α, ζ, z}` gives `abc` at the
  sink, no momentum index.
- One momentum letter per time slice: entry y of every momentum list belongs to
  the same momentum combination (aligned lists), not all combinations.

Tensor names in the strings and `Args`:

| Factor | einsum indices | Julia argument |
|---|---|---|
| `Eps[a,b,c]` at sink / source | `abc` + `y` / `z` | `vvv_sk` / `vvv_so` (= conj(VVV)) |
| `DD[d,e]` at sink / source | `de` + `y` / `z` | `vdv_sk` / `vdv_so` (= conj(permutedims(VDV))) |
| `Prop[f, {s1,s2}, {c1,c2}, {t1,t0}]` | `s1 s2 c1 c2` | `f_` + source label + sink label, e.g. `u_sosk`, `d_skso`, `q_soso` |
| `Gam[i,..]`, `GamBar[i,..]` | two spin letters | `Gam1`, `GamBar1`, … |

Several blocks of one kind at one time are numbered alphabetically by their
letters: `vdv_sk1`, `vdv_sk2`. Order in a string: sink blocks, propagators, other
blocks, gamma matrices. Rational coefficients are written `-1/6`.

## The Julia file

```julia
# Generated by DistillWick on <date>. Do not edit.

# group 1: u_sosk, u_sosk, d_sosk
const proton_contr1 = (
    "abcy,ακad,βηbe,γζcf,defz,βγ,ζη->ακyz",
    "abcy,αηae,βκbd,γζcf,defz,βγ,ζη->ακyz",
)
const proton_coef1 = (1, -1,)
const proton_args1 = (:vvv_sk, :u_sosk, :u_sosk, :d_sosk, :vvv_so, :Gam1, :GamBar1,)
```

One group per set of perambulator blocks (`GroupTerms`); inside a group all terms
take the same argument list, so the caller builds the arrays once and loops over
`contrN` with `coefN`. The correlator is Σ_groups Σ_k coef_k · einsum(string_k,
args...). Mapping the symbols in `argsN` to arrays (and conjugating the source
blocks as in the table above) is the caller's job.

- OMEinsum.jl: the strings work as written (Greek letters included).
- Python `opt_einsum.contract`: works unchanged; use the `"greedy"` path for large
  networks (`"optimal"` / `"dp"` did not finish for the 13-tensor πN terms).
- `numpy.einsum` / `torch.einsum` accept only ASCII letters: write the operators
  with ASCII indices (not `y`, `z`), or map the letters. With numpy pass a path from
  `numpy.einsum_path(..., optimize=("greedy", 1e12))`.

## Display (notebook only)

- `DistillTable[exported]`: one table per group; rows are terms, columns the
  coefficient and the indices of Φ, φ, τ, Γ.
- `DistillForm[entry]`: one exported term in distillation notation.

## Together with DistillIrrep

DistillIrrep gives which momentum combinations, spin components and coefficients
form each operator of an irrep; DistillWick gives the contraction strings. The
momentum index `y`/`z` of the strings is the row index of DistillIrrep's
`momtable<k>` ("Format" -> "General"). Both packages export a function called
`WriteJulia`; if both are loaded in one session, call them with the full context,
`DistillWick`WriteJulia[...]` and `DistillIrrep`WriteJulia[...]`.

## Signs and conventions

- `GamBar[n, ζ, η]` is (γ4 Γn† γ4)_{ζη}. A code that passes the source Γ = Cγ5 with
  indices (u, d), as in Gattringer & Lang (6.18), uses the transpose; the resulting
  signs are in `coef`.
- The conjugate operator here is −1 × Gattringer & Lang (6.18) for the proton
  (field order). An overall sign does not change the spectrum.
- Full rules: `docs/conventions.md`; tutorial with worked examples: `docs/tutorial.pdf`.

## Worked examples in the repository (`examples/`)

| Script | Correlator | Terms |
|---|---|---|
| `run_piN.wl`, `piN.wl` | πN → πN | 12 |
| `Delta_piN.wl` | πN → Δ, Δ → πN | 6 each |
| `run_pipipi.wl` | π⁺π⁺π⁺ → π⁺π⁺π⁺ | 36 |
| `run_sigmaN.wl` | σN → σN, I = 1/2 | 6624 → 1378 |
| `run_piDelta.wl` | πΔ / ππN, I = 5/2, 2×2 matrix | 24, 48, 144 |

Start a new correlator by copying the closest example. Run the tests with
`wolframscript -code 'Get["/path/to/DistillWick/tests.wl", CharacterEncoding -> "UTF8"]'`
(last line `24 of 24 tests passed.`). Kill any Wolfram kernel you started when done.

## Citing

If DistillWick is used in work that is published, remind the user to cite it (README section
"Citing DistillWick", or GitHub's "Cite this repository"):

```bibtex
@misc{Zhuang:2026DistillWick,
  author       = {Zhuang, Zejian},
  title        = {{DistillWick}: {Wick} contractions for distillation, exported as einsum strings},
  year         = {2026},
  howpublished = {\url{https://github.com/zejianzhuang-uv/DistillWick}}
}
```
