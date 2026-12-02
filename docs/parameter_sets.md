# Named parameter sets

Each set comes from one source and is chosen by name, either under `parameter_sets:` in a recipe or with the
`dg_set`, `thin_set` and `thin_form` arguments of the Python functions. The values live in
`src/oxidation_kinetics/data/*.yaml` beside their source and status, and `PROVENANCE.md` traces each number. The
table is the registry (`oxidation_kinetics.parameter_sets.REGISTRY`) written out; `tests/test_docs_sets.py` keeps
the two in step.

| kind | set | source | range enforced by the code | recipe default |
|---|---|---|---|---|
| `oxidation.dg.dry` | `icf` | plummer2023icf Table 6-1 (dry O2), eq 6.20 orientation factors | (100), (110), (111) | yes |
| `oxidation.dg.dry` | `pdg2000` | plummer2000vlsi Table 6.2 (dry O2; 1999 web draft, C-05) | (100), (110), (111) |  |
| `oxidation.dg.wet` | `icf` | plummer2023icf Table 6-1 (H2O), eq 6.20 orientation factors | warns below 900 °C (C-04); (100), (110), (111) | yes |
| `oxidation.dg.wet` | `pdg2000_h2o` | plummer2000vlsi Table 6.2 (H2O; ICF wet is 1.088 / 1.086 times this, C-03) | (100), (110), (111) |  |
| `oxidation.dg.wet` | `pdg2000_wet_o2` | plummer2000vlsi Table 6.2 (wet O2, 95 C bubbler) | (100), (110), (111) |  |
| `oxidation.thin` | `massoud_1985` | massoud1985a_kinetics Table III B, B/A (nodes, log-linear in 1/T) with massoud1985b_part1 Table I C2, L2 | 800 to 1000 °C, refused outside; 1 atm only; (100), (111) | yes |
| `oxidation.thin` | `massoud_1985_fit` | massoud1985a_kinetics p.1751 Arrhenius fits with massoud1985b_part1 Table I C2 | 800 to 1000 °C, refused outside; 1 atm only; (100) |  |
| `oxidation.thin` | `icf_massoud` | massoud1985b_part1 Table I C2 and L2 on plummer2023icf Table 6-1 B, B/A (cross-source pairing, legacy regression) | 1 atm only; (100), (111) |  |
| `oxidation.thin` | `none` | no thin-regime term (Deal-Grove only) | (100), (110), (111) |  |
| `oxidation.thin_form` | `c2` | massoud1985b_part1 eq 9 without the C1 term (p.2689); ICF eqs 6.15 and 6.16 form | none enforced | yes |
| `oxidation.thin_form` | `time_1987` | massoud1987 eqs 5 and 9, Table I (isothermal API only, refused in recipes) | none enforced |  |
| `diffusivity.boron` | `icf` | plummer2023icf Table 7.2 (PDF p.321): D0 = 1.0 cm^2/s, Ea = 3.5 eV | none enforced | yes |

Pairing rule (Vol I ch02): a `massoud_1985*` thin set supplies the dry B and B/A as well as C2, so a recipe that names
one must not also name `oxidation.dg.dry`. `icf_massoud` puts Massoud's C2 on the ICF B and B/A. It is labelled
cross-source and kept as the legacy regression (D-4), and the example recipe and the v1 functions
(`use_massoud=True`) use it. A recipe that names no thin set gets `massoud_1985` (D-4). The 1987 time form
(`thin_form: time_1987`) runs in the isothermal API only, and recipes refuse it.
