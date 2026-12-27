<p align="center"><img src="docs/logo-name.svg" alt="DistillWick" width="440"></p>
<p align="center"><a href="https://zejianzhuang-uv.github.io/DistillWick/docs/"><b>Documentation website</b></a></p>

# DistillWick

Wick contractions in Mathematica, exported as einsum strings for lattice QCD correlators computed with
distillation.

You write hadron operators with quark fields, gamma-matrix insertions, the Levi-Civita symbol and the color delta.
DistillWick

1. computes all Wick contractions, with the Grassmann signs;
2. optionally merges the terms that are equal for degenerate light quarks (`m_u = m_d`);
3. writes every term as an einsum string over distillation blocks (baryon block Φ = VVV, meson block φ = VDV,
   perambulators τ) and Γ matrices;
4. groups the terms by their perambulator blocks and writes a Julia file with the strings, coefficients and
   argument names.

The strings are meant for [OMEinsum.jl](https://github.com/under-Peter/OMEinsum.jl); they work unchanged with
Python's [opt_einsum](https://github.com/dgasmith/opt_einsum). The index letters are the ones you write in the
operators; the examples use Greek letters for spin, but if you write only ASCII letters (avoiding `y` and `z`)
the strings also work with `numpy.einsum` and `torch.einsum`. DistillWick only produces the strings; loading the
data and running the contractions is left to your own code.

**Operators in the lattice irreps: use [DistillIrrep](https://github.com/zejianzhuang-uv/DistillIrrep).**
DistillWick contracts the quark fields of the hadron operators; it does not project the operators onto the
irreps of the cubic group. The two-hadron and three-hadron operators of an irrep (which momentum combinations, which spin
components, which coefficients) are computed with DistillIrrep, our companion package, which exports them to
Julia. The production code combines both: DistillIrrep gives the operator coefficients, DistillWick the einsum
strings for the contractions.

**If you use DistillWick, please cite it:** see [Citing DistillWick](#citing-distillwick).

## Highlights

- **One string per Wick term: the physics stays readable.** A term is not split into hand-made steps with
  intermediate tensors. Every hadron block, quark line and Γ matrix is visible in one string, which can be compared
  directly with its quark-line diagram; the order of contraction is left to an optimizer. See
  [Reading a string](#reading-a-string).
- **Checked against production code and real data.** For πN → πN (12 terms) and πN ↔ Δ (6 terms each way),
  every generated term, sign included, agrees with an independent hand-written production code. On lattice
  data the exported πN strings reproduce the production correlator to a relative difference of 10⁻¹⁶.
- **Reproduces an independent package.** For all 9 correlators of
  [PyTorTractor](https://github.com/Herzallah15/PyTorTractor)'s reference set that we compared (σN, Nπ, πΔ,
  p, pπ⁺, pπ⁺π⁺, pπ⁺π⁻, (ππ)_{I=0}, π⁺π⁺π⁺), DistillWick gives the same diagrams; for σN, Nπ and πΔ also the
  same weight of every diagram.
- **Three-hadron systems.** The same input handles meson–meson–meson (π⁺π⁺π⁺, 36 Wick terms) and
  meson–meson–baryon (ππN) operators, including the I = 5/2 πΔ–ππN matrix (24, 48 and 144 terms) and
  σN → σN in the Roper channel (6624 terms, 1378 after merging).

Details of each check are in [Validation](#validation).

## Example: πN → πN

DistillWick is used in my current research on the Δ(1232) resonance in πN scattering with lattice QCD.
The πN → πN correlator has 12 Wick terms, which fall into 4 hadron-level diagrams:

![The 12 Wick terms of πN → πN as 4 hadron-level diagrams](figures/piN_piN_diagrams.png)

Sink t₁ on the left, source t₀ on the right; ×n is the number of Wick terms. Blue: quark line t₀ → t₁,
red: t₁ → t₀, green dashed: inside one time slice. (d) is the disconnected π × N diagram.
The script is [`examples/run_piN.wl`](examples/run_piN.wl); the generated Julia file is in `examples/output/`.

The transition correlators πN → Δ⁺⁺ and Δ⁺⁺ → πN have one hadron-level diagram each, with 6 Wick terms
(script [`examples/Delta_piN.wl`](examples/Delta_piN.wl), colours as above):

![πN → Δ and Δ → πN diagrams](figures/piN_Delta_diagrams.png)

## Requirements

Mathematica / Wolfram (tested with 13.3 and 15.0) or `wolframscript`. No other packages.

## Installation

```mathematica
Import["https://raw.githubusercontent.com/zejianzhuang-uv/DistillWick/main/install.m"];
InstallDistillWick[]
```

This copies the package to `$UserBaseDirectory/Applications/DistillWick`. Running it again installs the latest
version and deletes the old one first. Then load the package in any session with

```mathematica
<<DistillWick`                (* or: Needs["DistillWick`"] *)
```

(start a new kernel session if an older version was already loaded). Without installing, you can also load the
file directly: `Get["/path/to/DistillWick/DistillWick.wl", CharacterEncoding -> "UTF8"]`.

Both can be evaluated again in the same kernel: `<<` reads the package again, `Needs` skips a package that is
already loaded. Results computed before are kept.

Loading prints a short message with the documentation link and the citation. To turn it off, set
`$DistillWickStartupMessages = False` before loading.

## Quick start

```mathematica
<<DistillWick`

(* proton P = eps_abc u_a (u_b Γ1 d_c) at the sink t1 and its conjugate at the source t0 *)
protonSink = Eps[a, b, c] Gam[1, β, γ] *
  Quark[u, α, a, t1] ** Quark[u, β, b, t1] ** Quark[d, γ, c, t1];
protonSource = Eps[d, e, f] GamBar[1, ζ, η] *
  AntiQuark[d, ζ, f, t0] ** AntiQuark[u, η, e, t0] ** AntiQuark[u, κ, d, t0];

terms = WickContract[protonSink ** protonSource];     (* 2 Wick terms, opposite signs *)

exported = ExportEinsum[terms, {α, κ, y, z}, "TimeLabels" -> {t1 -> "sk", t0 -> "so"}];
(* coefficients -1, +1 and the strings
   "abcy,αηae,βκbd,γζcf,defz,βγ,ζη->ακyz", "abcy,ακad,βηbe,γζcf,defz,βγ,ζη->ακyz"
   y, z: sink and source momentum *)

WriteJulia["proton_contractions.jl", "proton", exported];
```

The files must be read as UTF-8 (`CharacterEncoding -> "UTF8"`) because of the Greek index letters.

## Reading a string

Each string is one Wick term, written like the formula on paper. The first term of the proton example, with
coefficient -1:

```
"abcy,αηae,βκbd,γζcf,defz,βγ,ζη->ακyz"
```

| Part | Meaning |
|---|---|
| `abcy` | proton at the sink, Φ with momentum `y` |
| `αηae`, `βκbd` | the two u quark lines, source → sink |
| `γζcf` | the d quark line, source → sink |
| `defz` | proton at the source, Φ* with momentum `z` |
| `βγ`, `ζη` | Γ₁ at the sink and Γ̄₁ at the source |
| `ακyz` | what remains: the spins and momenta of the correlator |

A letter that appears twice shows what is connected: `a` joins the first u quark line to the sink proton, `e` joins
it to the source proton. In the examples Greek letters are spins and Latin letters are eigenvectors.

The string says *what* is contracted, not in which order. An optimizer chooses the order, for example `TreeSA` in
OMEinsum.jl or `optimize="auto-hq"` in opt_einsum, so the code stays close to the physics and can still run fast.
It also makes checks simple: two codes can be compared term by term, sign included.

## Perambulator indices

The exported strings expect every perambulator in this index order:

```julia
peram[α, η, a, g, tq_idx, tqbar_idx]      # size (4, 4, Nev, Nev, Nt, Nt)
```

Here `tq_idx = t_q + 1` and `tqbar_idx = t_qbar + 1`: the time slices start from 0, Julia arrays from 1.

| Axis | Index | Meaning | Belongs to |
|---|---|---|---|
| 1 | `α` | spin | q end: where the quark line **ends** |
| 2 | `η` | spin | q̄ end: where the quark line **starts** |
| 3 | `a` | eigenvector | q end |
| 4 | `g` | eigenvector | q̄ end |
| 5 | `tq_idx` | time slice | q end |
| 6 | `tqbar_idx` | time slice | q̄ end (the time at which the Dirac operator was inverted) |

**The q end always comes first, the q̄ end second.** Which of them is the source or the sink of the correlator
depends on the quark line. The names in the Julia file read "from → to": `u_sosk` runs from the source (`so`) to
the sink (`sk`). In the table, `tsk_idx = t_sk + 1` and `tso_idx = t_so + 1`.

| Name | Quark line | `α`, `a` are at | `η`, `g` are at | Array |
|---|---|---|---|---|
| `f_sosk` | source → sink | sink | source | `peram[:, :, :, :, tsk_idx, tso_idx]` |
| `f_skso` | sink → source | source | sink | `peram[:, :, :, :, tso_idx, tsk_idx]` |
| `f_soso` | inside the source | source | source | `peram[:, :, :, :, tso_idx, tso_idx]` |
| `f_sksk` | inside the sink | sink | sink | `peram[:, :, :, :, tsk_idx, tsk_idx]` |

![The four propagators between source and sink, with the index order of the perambulator array](figures/propagator_cases.svg)

Blue: q end; red: q̄ end; `f` is the flavor. The sink is drawn on the left. In distillation the color
indices a and g become eigenvector indices.

If your perambulators are stored in another order, permute them once after loading. For example, for an array
`mine[a, α, g, η, tq_idx, tqbar_idx]`:

```julia
peram = permutedims(mine, (2, 4, 1, 3, 5, 6))
```

## Functions

| Function | Purpose |
|---|---|
| `Quark`, `AntiQuark`, `**` | quark fields (flavor, spin, color, time) and their Grassmann product |
| `Gam`, `GamBar`, `Eps`, `DD` | Γ insertions, their conjugates γ4 Γ† γ4, Levi-Civita symbol, meson color delta |
| `WickContract[expr]` | list of `WickTerm[coef, factors, propagators]`, one per Wick term |
| `MergeIsospin[terms]` | `m_u = m_d`: u, d → q, equal terms added, zeros dropped |
| `GroupWickTerms[terms]` | terms grouped by propagator type (flavor and times) |
| `ExportEinsum[terms, out, "TimeLabels" -> ...]` | einsum string, coefficient and argument names of every term |
| `GroupTerms[exported]` | groups with a common argument list |
| `WriteJulia[file, name, exported]` | Julia file with `name_contr1`, `name_coef1`, `name_args1`, ... |
| `DistillTable`, `DistillForm` | notebook display in the distillation notation |

The conventions (field order, conjugation rule, index rules, propagator, export) are in
[`docs/conventions.md`](docs/conventions.md).

## Examples

| Script (`examples/`) | Correlator | Wick terms |
|---|---|---|
| `piN.wl`, `run_piN.wl` | πN → πN | 12 |
| `Delta_piN.wl` | πN → Δ, Δ → πN | 6 each |
| `run_pipipi.wl` | π⁺π⁺π⁺ → π⁺π⁺π⁺ | 36 |
| `run_sigmaN.wl` | σN → σN (Roper channel, I = 1/2) | 6624 → 1378 after `MergeIsospin` |
| `run_piDelta.wl` | πΔ and ππN, I = 5/2 (2 × 2 matrix) | 24, 48, 144 |

The exported Julia files are in `examples/output/`.

## Tests

```sh
wolframscript -code 'Get["/path/to/DistillWick/tests.wl", CharacterEncoding -> "UTF8"]'
```

The last line is `24 of 24 tests passed.`

## Validation

**Short answer: yes, DistillWick reproduces the other codes**, at the level given in the column "Compared".

| Reference | Correlator | Compared | Result |
|---|---|---|---|
| our hand-written production code | πN → πN | every Wick term: blocks, indices, coefficient, sign | 12/12 terms identical |
| our hand-written production code | πN → Δ, Δ → πN | the same | 6/6 terms identical, each way |
| production code on lattice data | πN → πN | the correlator from the exported strings | relative difference 10⁻¹⁶ |
| PyTorTractor | σN (N(ππ)_{I=0}) | diagrams, and the weight Σ\|c\| of each diagram | same 99 diagrams, every weight equal |
| PyTorTractor | Nπ, I = 1/2 | the same | same 4 diagrams, every weight equal |
| PyTorTractor | π⁺Δ⁺⁺ | the same | same 2 diagrams, weights 6 and 18 in both |
| PyTorTractor | p, pπ⁺, pπ⁺π⁺, pπ⁺π⁻ | number of diagrams | 1, 4, 42, 42 in both |
| PyTorTractor | (ππ)_{I=0}, π⁺π⁺π⁺ | number of diagrams | 9, 36 in both |

- **Diagram** here means a hadron-level graph: which hadron each quark line connects. PyTorTractor stores its
  diagrams at the level of quark slots inside a baryon and merges slot patterns that are equal by the baryon
  symmetry (367 for σN, where DistillWick has 1378 terms after `MergeIsospin`). Reduced to hadron-level graphs,
  both lists are the same.
- The two codes split a graph into terms differently, so against PyTorTractor the sum of |coefficients| per
  graph is compared, not each signed term. The signs are checked term by term against the production code.
- Not yet checked against any reference: ππN → πΔ (48 terms).

The scripts are in `examples/` (`run_sigmaN.wl`, `run_piDelta.wl`, `run_pipipi.wl`); the details are in the
tutorial.

## Using DistillWick with an AI assistant

The file [`skills/distillwick/SKILL.md`](skills/distillwick/SKILL.md) is a short usage guide written for AI
coding assistants: the input rules, the functions and options, the export formats and the common
errors. With it, an assistant writes DistillWick code from the actual API instead of guessing.

- **Claude Code**: copy the folder to your skills folder; Claude then loads it whenever a task
  uses DistillWick.
  ```sh
  mkdir -p ~/.claude/skills/distillwick
  curl -L -o ~/.claude/skills/distillwick/SKILL.md \
    https://raw.githubusercontent.com/zejianzhuang-uv/DistillWick/main/skills/distillwick/SKILL.md
  ```
  For a single project, use `.claude/skills/distillwick/` inside the project instead of `~/.claude/skills/`.
- **Other assistants** (Codex, Cursor, Copilot, ChatGPT, …): add the file to the conversation or
  the project context, or point to it from your `AGENTS.md` or rules file, e.g.
  "Before writing DistillWick code, read `skills/distillwick/SKILL.md`."

## Documentation

- [`docs/tutorial.pdf`](docs/tutorial.pdf): tutorial with all conventions and worked examples
  (source in `tutorial/`).
- [`docs/slides.pdf`](docs/slides.pdf): short presentation.
- `skills/distillwick/SKILL.md`: usage guide for AI assistants (see above).
- `figures/`: quark-line diagrams; `tools/`: the Python scripts that draw them.

## Citing DistillWick

DistillWick is our own approach to the contractions of distillation correlators: the Wick contraction is done symbolically, once, and every term is exported as an einsum string over distillation blocks and perambulators, grouped so that the contraction code only evaluates strings. If DistillWick helps your work, please cite it:

```bibtex
@misc{Zhuang:2026DistillWick,
  author       = {Zhuang, Zejian},
  title        = {{DistillWick}: {Wick} contractions for distillation, exported as einsum strings},
  year         = {2026},
  howpublished = {\url{https://github.com/zejianzhuang-uv/DistillWick}}
}
```

GitHub's "Cite this repository" button (from [`CITATION.cff`](CITATION.cff)) gives the same entry in other formats.

## References

- M. Peardon *et al.*, Phys. Rev. D **80**, 054506 (2009), [arXiv:0905.2160](https://arxiv.org/abs/0905.2160)
  (distillation).
- C. Morningstar *et al.*, Phys. Rev. D **83**, 114505 (2011), [arXiv:1104.3870](https://arxiv.org/abs/1104.3870)
  (stochastic LapH).

### Software used with DistillWick

- [OMEinsum.jl](https://github.com/under-Peter/OMEinsum.jl): Julia einsum backend the exported strings are written for.
- [opt_einsum](https://github.com/dgasmith/opt_einsum): D. G. A. Smith, J. Gray, J. Open Source Softw. **3**, 753 (2018),
  [doi:10.21105/joss.00753](https://doi.org/10.21105/joss.00753).
- [PyTorTractor](https://github.com/Herzallah15/PyTorTractor) (H. Alharazin): independent contraction package used for
  the cross-checks in [Validation](#validation).

### Related tools for Wick contractions

- [Simplified-Wick-Contractions](https://github.com/Herzallah15/Simplified-Wick-Contractions) (H. Alharazin).
- ConCorD: T. Shrimal, M. Padmanath, [arXiv:2611.36391](https://arxiv.org/abs/2611.36391),
  [repository](https://github.com/Tanishk-Shrimal/ConCorD).
- LQCDMaster (`generate_einsum`): H. Gao *et al.*, [arXiv:2607.15001](https://arxiv.org/abs/2607.15001),
  [repository](https://github.com/sjtu-sai-agents/LQCD_Master).
- Quark Contraction Tool (QCT): D. Djukanovic, [arXiv:1603.01576](https://arxiv.org/abs/1603.01576).
- [AutoWick](https://github.com/andreas-hackl/AutoWick) (A. Hackl), used in A. Hackl, C. Lehner,
  [arXiv:2412.17442](https://arxiv.org/abs/2412.17442).
- [Qlattice auto_contractor](https://github.com/jinluchang/Qlattice) (L. Jin *et al.*).
- [PerambulatorContractions.jl](https://github.com/ResStump/PerambulatorContractions.jl) and
  [sLapH-contractions](https://github.com/HISKP-LQCD/sLapH-contractions).

## Contact

If you have any questions or problems with DistillWick, please contact me:
[zejian.zhuang@ific.uv.es](mailto:zejian.zhuang@ific.uv.es) or
[zejian.zhuang@uv.es](mailto:zejian.zhuang@uv.es).

<p><img src="docs/contact-card.svg" width="583" alt="Zejian Zhuang (庄泽坚), PhD student, Institut de Física Corpuscular (IFIC), CSIC – Universitat de València, C/ Catedrático José Beltrán, 2, 46980 Paterna (Valencia), Spain"></p>

## License

MIT, see [`LICENSE`](LICENSE).
