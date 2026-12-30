# Provenance

Author model family: Gemini (Google)
Referee model family: ChatGPT (OpenAI), Grok (xAI)
Priority auditor model family: ChatGPT (OpenAI), Grok (xAI)

## Timeline

| Date (UTC) | Step |
|---|---|
| 2026-12-30 | Analytic proof construction (unit p-sine Prufer variational formula, lobe Riccati monotonicity, convex homotopy escape bound, forced right lobe, secant contradiction, and Airy asymptotic dip). |
| 2026-12-30 | Formalized 6 core theorems in Lean 4 (`lean/MixedPlapAiry/Basic.lean`, `lean/Challenge.lean`), verified zero-libm IEEE-754 C99 interval certifier (`code/airy_dip_cert.c`), pure-Python checks (`code/check_mixed_plap.py`), figures, paper, and intro (v1.0). |
| 2026-12-30 | Independent cross-family refereeing (ChatGPT (OpenAI) and Grok (xAI)), Qwen (Alibaba) MT-45 writing review, and adversarial boundary-hypothesis scan (`results/boundary_scan.txt`). |

## Not done

- No human referee has examined the proof.
- Uniqueness of the minimizing slope `c_*` for `inf_{c >= 0} R_p(cx)` is neither claimed nor proved.
- The Lean 4 project formalizes the algebraic and sign-order assembly steps (`secant_sign`, `strict_secant_integral`, `right_lobe_forced`, `nonlinear_excluded`, `escape_bound`, `airy_dip`) rather than the ODE, Sobolev, and Airy analytic foundations.
- The Python shooting checks cover finite grids and selected test potentials only.

## Authorship

- Idea and mathematical direction: Michaël Perreault.
- AI assistance: disclosed in the paper's `Use of AI` section using canonical product-family names (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Grok (xAI)`, `Qwen (Alibaba)`), checked by independent cross-family referees.

## Unformalized-Prose Lemma Inventory

| Lemma / Result | Status (new or cited) | Why not in Lean/C99 | Checked by independent referee family |
|---|---|---|---|
| Lemma 2.1 (`lem:prufer`: regular unit p-sine Prufer flow and variational derivative) | new presentation using unit p-sine Prufer coordinates; potential derivative formula matches [YZ11, Theorem 1.2] | C1 ODE implicit function theorem and integrating factor not formalized in Lean 4 | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 3.1 (`lem:riccati`: lobe Riccati monotonicity of v/u and nodal structure of D) | new | Riccati asymptotic expansion at 0+ and backward integration from 1 proved in prose | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 4.1 (`lem:escape`: uniform large-slope escape bound and attainment) | new | Ljusternik-Schnirelmann min-max monotonicity proved in prose; algebraic step `escape_bound` proved in Lean 4 | ChatGPT (OpenAI), Grok (xAI) |
| Theorem 1.1 (`thm:reduction`: all-p linear-potential reduction) | new | Variational optimality and continuity of D proved in prose; `secant_sign`, `strict_secant_integral`, `right_lobe_forced`, and `nonlinear_excluded` proved in Lean 4 | ChatGPT (OpenAI), Grok (xAI) |
| Lemma 5.1 (`lem:airy_asym`: Airy determinant asymptotics and sub-Airy approach) | new (uses standard Airy asymptotics [DLMF24]) | Airy ODE asymptotics proved in prose; final ratio step `airy_dip` proved in Lean 4 | ChatGPT (OpenAI), Grok (xAI) |
| Theorem 1.2 (`thm:airy_dip`: finite-slope sub-Airy dip for p = 2) | new | Continuity and global attainment proved in prose; finite-slope dip at c = 64 certified in zero-libm C99 (`code/airy_dip_cert.c`) | ChatGPT (OpenAI), Grok (xAI) |

## Cross-Family Adversarial Priority Audit

- Auditor model family: ChatGPT (OpenAI), Grok (xAI)
- Adjacent works audited:
  - [AB89] (`doi:10.1007/BF01219657`), [AB89b] (`doi:10.1090/S0002-9939-1989-0942630-X`), and [AB93] (`doi:10.1006/jdeq.1993.1047`): proof bodies and intermediate estimates inspected for Dirichlet ratios, symmetric single-well gaps, and Sturm-Liouville ratios; mixed Dirichlet-Neumann convex potentials are not covered there.
  - [HK05] (`doi:10.1090/S0002-9939-05-08100-1`) and [CH10] (`doi:10.1007/s10474-010-0009-7`): proof bodies and comparison hypotheses inspected; [CH10] establishes monotonicity of half-line Dirichlet eigenvalue gaps under boundary translation rather than finite-interval mixed Dirichlet-Neumann eigenvalue ratios with broken parity.
  - [DEM89] (`doi:10.1016/0022-0396(89)90093-4`), [YZ11] (`doi:10.1090/S0002-9947-2010-05051-2`), [ACH20] (`arXiv:2002.06900`), and [CWZ15] (`arXiv:1501.03228`): proof scopes inspected for p-Laplacian nodal theory, potential differentiability, Robin fundamental gaps, and mixed principal eigenvalues; none establishes all-p convex linear reduction for R_p or the p = 2 finite-slope sub-Airy dip.
  - Conical/Dirichlet/Neumann spectral ratio papers by the author (including the Dirichlet/Neumann tensor-power Polya papers and Zenodo records surfaced in `lit-check`): checked to ensure distinct domains and theorems; none treats 1D mixed Dirichlet-Neumann p-Laplacian convex reduction or the Airy dip.
- Scope note: Inspected proof bodies and intermediate estimates of the cited comparison papers; dated automated `lit-check` queries across arXiv, OpenAlex, Crossref, Zenodo, GitHub, and Hexagon plus manual Crossref/arXiv/Zulip checks completed on 2026-12-30. MathSciNet, zbMATH, and Google Scholar were not queried.
- Verdict: CLEAR (prior Dirichlet, symmetric single-well, half-line gap, and p-Laplacian potential-differentiability results are cited openly; the all-p mixed Dirichlet-Neumann linear reduction without uniqueness and the p = 2 finite-slope sub-Airy dip are CLEAR).
