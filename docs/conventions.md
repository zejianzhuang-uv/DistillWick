# DistillWick conventions

This file fixes the notation of the input, the output of `WickContract` and the export to einsum strings.
The tutorial (`docs/tutorial.pdf`) explains the same with examples.

## Definition of a quark field in the input
$q^{u,a}_{\alpha}(t)$ and $\bar q^{u,g}_{\eta}(t)$
- $q$: the quark field; $\bar q = q^\dagger\gamma_4$: the antiquark field
- $u$: the flavor
- $\alpha$, $\eta$: the Dirac spinor index
- $a$, $g$: the color index (in distillation it becomes the eigenvector index)
- $t$: the time slice
- Quark fields anticommute; the order in which they are written fixes the overall sign.

Mathematica heads (argument order: flavor, spin, color, time, same as in the propagator):
```mathematica
Quark[u, α, a, t]        (* q^{u,a}_α(t)    *)
AntiQuark[u, η, g, t]    (* q̄^{u,g}_η(t)    *)
```
A product of fields is written with the non-commutative product `**`, which keeps the Grassmann order:
```mathematica
Quark[u, α, a, t1] ** AntiQuark[u, η, g, t0]
```

## Gamma matrices in the operators
Every gamma-matrix insertion in an operator (e.g. $C\gamma_5$ between two quarks of a baryon) is written as a
symbolic matrix $\Gamma_1, \Gamma_2, \dots$. The generator never uses their numerical values; the matrices are
passed to the contraction only at run time (as the Julia arguments `Gam1`, `GamBar1`, ...).
- $(\Gamma_i)_{\alpha\beta}$: the $i$-th gamma insertion
- $\bar\Gamma_i = \gamma_4 \Gamma_i^\dagger \gamma_4$: the insertion in the conjugate operator

Mathematica heads (not `Gamma`, which is the built-in Gamma function):
```mathematica
Gam[i, α, β]       (* (Γ_i)_{αβ}  *)
GamBar[i, α, β]    (* (Γ̄_i)_{αβ}  *)
```
`Gam`, `GamBar`, the Levi-Civita symbol `Eps[a, b, c]` (baryons) and the color delta `DD[a, b]` (mesons, as in QCT;
not the built-in `KroneckerDelta`, which evaluates `KroneckerDelta[a, a]` to 1) are ordinary numbers for the
Grassmann algebra; they multiply the field product with `Times`. The meson color delta is written explicitly with
two index names, (antiquark, quark), instead of a repeated color index; e.g. $\pi^+ = \bar d\gamma_5 u$ and its
conjugate:
```mathematica
Pion[t_]    := DD[d, e] Gam[2, ι, κ]    AntiQuark[d, ι, d, t] ** Quark[u, κ, e, t]
PionBar[t_] := DD[i, j] GamBar[2, λ, μ] AntiQuark[u, λ, i, t] ** Quark[d, μ, j, t]
```
(`Pi` cannot be used as a name: it is the built-in constant π.)

Example: the proton $u\,u\,\Gamma_1 d$,
$$P_\alpha(t) = \epsilon_{abc}\, u^a_\alpha\, (u^b_\beta\, (\Gamma_1)_{\beta\gamma}\, d^c_\gamma),$$
and its conjugate
$$\bar P_\alpha(t) = \epsilon_{def}\, (\bar d^f_\zeta\, (\bar\Gamma_1)_{\zeta\eta}\, \bar u^e_\eta)\, \bar u^d_\alpha:$$
```mathematica
P[α_, t_] := Eps[a, b, c] Gam[1, β, γ] *
    Quark[u, α, a, t] ** Quark[u, β, b, t] ** Quark[d, γ, c, t]
PBar[α_, t_] := Eps[d, e, f] GamBar[1, ζ, η] *
    AntiQuark[d, ζ, f, t] ** AntiQuark[u, η, e, t] ** AntiQuark[u, α, d, t]
```
(Taking the conjugate reverses the order of the fields and replaces $\Gamma_i \to \bar\Gamma_i$ with the two
indices swapped.)

Comparison with Gattringer & Lang, *Quantum Chromodynamics on the Lattice*, eqs. (6.16) and (6.18):
with $\Gamma_1 = C\gamma_5$, `P` is (6.16) without the parity projector $P_\pm$, and `PBar` is $-1$ times
(6.18) without $P_\pm$. The sign comes from swapping $\bar d$ and $\bar u$, using
$\bar\Gamma_1^T = C\gamma_5$ (checked by hand in the chiral representation, for $C\gamma_5$ only).
The book gives (6.18) only up to an overall sign. An overall sign does not change the spectrum; we keep the rule
above for every operator. The projector $P_\pm$ is applied in the analysis (all four open spin components are
kept).

## Index rules
- Every index is named explicitly by the user; the generator never renames indices.
- In one correlator, every summed (dummy) index name is used by exactly one operator, e.g. color $a, b, c$ and
  spin $\beta, \gamma$ in $P$, color $d, e, f$ and spin $\eta, \zeta$ in $\bar P$.
- A summed index appears exactly twice in a term, an open index exactly once. The generator checks this and
  stops with an error otherwise.

## Definition of a propagator in the output
$S_{\alpha\eta}^{u,ag}(t' \leftarrow t)$
- $S$: the inverse of the Dirac operator
- $\alpha$: the Dirac spinor index at the sink time $t'$
- $\eta$: the Dirac spinor index at the source time $t$
- $u$: the flavor
- $a$: the color index at the sink time $t'$
- $g$: the color index at the source time $t$
- $t$: the source time
- $t'$: the sink time

Wick contraction of one quark-antiquark pair (same flavor):
$$\langle q^{u,a}_{\alpha}(t')\, \bar q^{u,g}_{\eta}(t) \rangle = S_{\alpha\eta}^{u,ag}(t' \leftarrow t)$$
A pair with different flavors gives zero.

Mathematica head of the output (q end first, q̄ end second, everywhere; for a line from the sink to the source
the q end is at the source):
```mathematica
Prop[u, {α, η}, {a, g}, {t1, t0}]    (* S^{u,ag}_{αη}(t1←t0) *)
```
## Output of `WickContract`
`WickContract[expr]` returns a list with one element per Wick term (not a sum, so that every term can be
checked and exported on its own):
```mathematica
{WickTerm[coef, {c-number factors}, {propagators}], ...}
```
- `coef`: the Grassmann sign ($\pm 1$) of this pairing times the numerical coefficient from the operators
  (e.g. $2$, $1/\sqrt 2$)
- `{c-number factors}`: `Eps[...]`, `DD[...]`, `Gam[...]`, `GamBar[...]`; operators in input order, and inside one
  operator in the canonical order of `Times` (`DD`, `Eps`, `Gam`, `GamBar`)
- `{propagators}`: one `Prop[...]` per contracted pair, ordered by flavor (in order of first appearance) and,
  within a flavor, by the position of the quark field in the input
- the order of the terms: the order of the pairings, flavor by flavor, as generated by `Permutations`
- terms are not merged and none is dropped (an empty list means no flavor-conserving pairing exists)

Single pair:
```mathematica
WickContract[Quark[u, α, a, t1] ** AntiQuark[u, η, g, t0]]
(* -> {WickTerm[ 1, {}, {Prop[u, {α, η}, {a, g}, {t1, t0}]}]} *)
WickContract[AntiQuark[u, η, g, t0] ** Quark[u, α, a, t1]]
(* -> {WickTerm[-1, {}, {Prop[u, {α, η}, {a, g}, {t1, t0}]}]} *)
```

Proton two-point function $\langle P_\alpha(t_1)\, \bar P_\kappa(t_0) \rangle$, i.e. `WickContract[P[α, t1] ** PBar[κ, t0]]`:
```mathematica
{WickTerm[ 1, {Eps[a, b, c], Gam[1, β, γ], Eps[d, e, f], GamBar[1, ζ, η]},
   {Prop[u, {α, κ}, {a, d}, {t1, t0}], Prop[u, {β, η}, {b, e}, {t1, t0}], Prop[d, {γ, ζ}, {c, f}, {t1, t0}]}],
 WickTerm[-1, {Eps[a, b, c], Gam[1, β, γ], Eps[d, e, f], GamBar[1, ζ, η]},
   {Prop[u, {α, η}, {a, e}, {t1, t0}], Prop[u, {β, κ}, {b, d}, {t1, t0}], Prop[d, {γ, ζ}, {c, f}, {t1, t0}]}]}
```
(the fields in input order are $u_1 u_2 d_3 \bar d_4 \bar u_5 \bar u_6$; pairing $(1,6)(2,5)(3,4)$ is the
permutation $1\,6\,2\,5\,3\,4$ with 6 inversions, sign $+1$; pairing $(1,5)(2,6)(3,4)$ is $1\,5\,2\,6\,3\,4$
with 5 inversions, sign $-1$)

## Export to OMEinsum

### Distillation blocks
The operators keep the continuum form with `Eps` (the formulas stay readable). In distillation every quark field
is smeared, $q \to V V^\dagger q$, so a color index becomes an eigenvector index, and the export replaces each
color tensor by a distillation block with the same letters:

| In the operator | Exported tensor | Julia argument | Definition |
|---|---|---|---|
| `Eps[a, b, c]`, quarks at the sink | `abcy` | `vvv_sk` | $\sum_x e^{-ip\cdot x}\epsilon_{ijk} V_i(x,a) V_j(x,b) V_k(x,c)$ |
| `Eps[d, e, f]`, antiquarks at the source | `defz` | `vvv_so` = `conj(VVV)` | the same, complex conjugated |
| `DD[d, e]`, sink | `dey` | `vdv_sk` | $\sum_x V^*(x,d)\, e^{-ip\cdot x} V(x,e)$: (antiquark, quark) |
| `DD[i, j]`, source | `ijz` | `vdv_so` = `conj(permutedims(VDV))` | $\mathrm{VDV}^\dagger$, again (antiquark, quark) |

- The letters of the block are the letters of `Eps` or `DD`, in the same order; the momentum letter is appended.
- Momentum letters are fixed: `y` for blocks at the sink (label `"sk"`), `z` for blocks at the source (`"so"`).
  A block gets its letter only if that letter is among the output indices; otherwise it has no momentum index
  (e.g. the Delta at $P=0$: output `{α, ζ, z}` gives `abc` at the sink). `y` and `z` cannot be used as other indices.
- The time slice of an `Eps` or `DD` is the time of the fields that carry its indices.
- Two or more blocks with the same name at one time (e.g. the two pions of sigma at the sink) are numbered
  in alphabetical order of their letters: `DD[d,e]` -> `vdv_sk1`, `DD[f,g]` -> `vdv_sk2`. A single block keeps
  its plain name (`vdv_sk`).

### Tensors and index letters
Every index is one character and is used in the einsum string as it is written (the user chooses the letters, so
the strings can be made identical to the hand-written ones).

| Factor | einsum indices | Julia argument |
|---|---|---|
| `Prop[f, {σ1, σ2}, {e1, e2}, {t1, t0}]` | `σ1 σ2 e1 e2` (as the perambulator array: spin of q, spin of q̄, ev of q, ev of q̄) | `f_` + source label + sink label, e.g. `u_sosk` |
| `Eps[a, b, c]` | `a b c` + momentum letter | `vvv_sk`, `vvv_so` |
| `DD[d, e]` | `d e` + momentum letter | `vdv_sk`, `vdv_so` |
| `Gam[i, σ1, σ2]`, `GamBar[i, σ1, σ2]` | `σ1 σ2` | `Gam1`, `GamBar1`, ... |

Time labels: `t1` (sink) is `sk`, `t0` (source) is `so`; e.g. `Prop[d, ..., {t0, t1}]` (from the sink to the source)
is `d_skso`.

Order of the tensors in a string: blocks at the sink time (label `"sk"`), propagators (`WickTerm` order), the other blocks, gamma matrices (factor order). Output indices: given by the user, e.g. `{α, κ, y, z}`.

### Exported file
One Julia file per correlator, read by `include`. The terms are grouped by their propagator blocks (`GroupTerms`):
terms with the same blocks form one group, and inside a group the tensors are reordered so that all terms take
the same argument list (for πN→πN: d inside one time slice, d_soso + d_sksk, or across, d_sosk + d_skso, as
`pn_contr1` / `pn_contr2`). One set of constants per group:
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

### Example: proton
`WickContract[P[α, t1] ** PBar[κ, t0]]` gives the two terms of the section above; exported with
`ExportEinsum[terms, {α, κ, y, z}, "TimeLabels" -> {t1 -> "sk", t0 -> "so"}]`:

| term | coef | string |
|---|---|---|
| direct | $+1$ | `abcy,ακad,βηbe,γζcf,defz,βγ,ζη->ακyz` |
| exchange | $-1$ | `abcy,αηae,βκbd,γζcf,defz,βγ,ζη->ακyz` |

### Note on `GamBar`
A code that passes the source $\Gamma_1 = C\gamma_5$ with the indices (u, d), as in Gattringer & Lang (6.18), uses
$\bar\Gamma_1^T$ instead of `GamBar[1, ζ, η]` (d, u). In the Dirac-Pauli representation $\bar\Gamma_1^T = C\gamma_5$
and $\bar\Gamma_2 = -\gamma_5$; the resulting signs are contained in `coef`. The exported $\pi N\to\pi N$ strings were
checked against such a hand-written code term by term and on lattice data (relative difference $10^{-16}$).

## Merging for m_u = m_d: `MergeIsospin`

`MergeIsospin[terms]` acts on the output of `WickContract`, before `ExportEinsum`. It sets the flavor of every
propagator `u` or `d` to `q` (one light perambulator), adds the terms that become equal (same factors, same
indices everywhere) and drops those whose coefficients add up to zero. The perambulator names become `q_sosk`
etc. Example: the pi0 two-point function, 6 terms -> 1; sigma N, 6624 -> 1378.
