# Questions to Ask

Questions for authors outside the FRB Repo. Xavier sends them. Each one can be copied into an email as it is. When an answer comes, write it under the question, with the date.

| # | For | About | What waits for the answer |
|---|---|---|---|
| 1 | V. Ravi, M. Sherman, F. Verdi | The sign of the DSA-110 RMs | The 15 RMs of Verdi2026. Perhaps also the 18 RMs of Sherman2024 that are in the Repo |
| 2 | A. Muller | Low Hα/Hβ of 20230526A and 20230708A | Nothing: the fluxes go in as published, and are revised if needed |
| 3 | A. Gordon, R. Shannon, L. Marnoch | HAWK-I Ks of 20230526A, 20230708A and 20240310A, and the stellar masses from them | The stellar mass of 20230526A, which is left out (QI12 in `prompts_ingest.md`), and the three Ks magnitudes, which stay in the JSONs for now (QI13) |
| 4 | A. Gordon | Errors of the stellar masses in Gordon2025 | Nothing: the masses go in with an error of 0.3 dex, and are revised if needed |
| 5 | I. Pastor-Marazuela | The photometric redshift of 20230503E | Nothing: 0.32 ± 0.15 goes in (QI14 in `prompts_ingest.md`), and is revised if needed |
| 6 | A. Muller | The nebular SFRs of the 12 FURBY hosts, and the metallicity limits of 20230708A | Nothing: the Repo computes its own SFRs from the Hα fluxes (QI31 in `prompts_ingest.md`), and has an upper limit for the metallicity (QI34) |
| 7 | A. Ibik | Dust, metallicities and one flux error in Ibik2024, and the metallicity of 20190417A in Ibik2024b | The metallicity of 20190417A is settled by Moroianu2026, so its part 3 need not be asked. The Repo computes its own nebular SFRs from the fluxes (QI37) |
| 8 | Y. Dong | The gas metallicities, line fluxes and one RM in Dong2026 | Nothing: the values of arXiv v1 go in, with `Z_gas` from the lines (QI43 in `prompts_ingest.md`), and are revised when the paper is published |
| 9 | X.-L. Chen, C.-W. Tsai | Which dust correction the line fluxes of Chen2025 have (20190520B) | The nine line fluxes of 20190520B, and Hγ, which are left out (QI50 in `prompts_ingest.md`). `SFR_nebular` stays at the value of Niu2022 until then (QI51) |
| 10 | M. Bhardwaj | The measured line fluxes of NGC 3252 in Bhardwaj2021b (20181030A) | Nothing: the fluxes go in with the dust correction of the host undone (QI53 in `prompts_ingest.md`), and are revised if needed |
| 11 | J. Jahns-Schindler, N. Tejos | The Hα flux of the host of 20240312D in Jahns-Schindler2026 | Nothing: the flux goes in as printed (QI63 and QI65 in `prompts_ingest.md`), and is revised if needed |
| 12 | V. Ravi | The Hα flux of the host of 20220912A in Ravi2023b | Nothing: the flux goes in as printed (QI72 in `prompts_ingest.md`), and is revised if needed |

## 1. The sign of the DSA-110 RMs

**For:** Vikram Ravi, Myles Sherman, Frank Verdi. **Status:** not asked.

> The RMs in Verdi et al. (2026, arXiv:2609.30616, Table A2) have the opposite sign to those in Sherman et al. (2024, ApJ 964, 131), for all 17 FRBs that are in both papers. The sizes agree. For example:
>
> | FRB | Sherman+2024 | Verdi+2026 |
> |---|---|---|
> | 20220207C | +162.48 | −162.48 ± 0.04 |
> | 20220307B | −947.2 | +947.23 ± 12.27 |
> | 20220825A | +750.2 | −750.23 ± 6.67 |
> | 20220920A | −830.3 | +830.25 ± 8.29 |
>
> 1. Which paper has the usual convention, where a positive RM means a magnetic field that points towards us?
> 2. Does the same change of sign apply to the RMs that are only in Verdi et al. (for example 20230124A, +1084.47)?
> 3. Were the host RMs in Table A2 computed with the same sign as the Galactic RMs that were subtracted?
> 4. Will the published version have the same signs?

**Answer:**

## 2. Low Hα/Hβ in two FURBY hosts

**For:** August Muller. **Status:** not asked.

> In Table 2 of Muller et al. (2026, ApJ 1001, 118), two hosts have an Hα/Hβ ratio well below 2.86, the value expected without dust:
>
> | FRB | Hα (1e-17) | Hβ (1e-17) | Hα/Hβ |
> |---|---|---|---|
> | 20230526A | 88.01 ± 0.71 | 56.2 ± 2.0 | 1.57 |
> | 20230708A | 14.02 ± 0.49 | 10.96 ± 0.60 | 1.28 |
>
> 1. Are these numbers right as printed? Could the UVB and VIS arms of X-shooter have a different flux scale or slit loss for these two hosts?
> 2. The Hα of 20230526A (88.01 ± 0.71) is almost the same as that of 20231226A (88.0 ± 1.2), and both have an SFR of 0.359. Is this a coincidence?
> 3. If a flux is wrong, do the SFR and the metallicity change too?

**Answer:**

## 3. HAWK-I Ks magnitudes of three CRAFT hosts

**For:** Alexa Gordon, Ryan Shannon, Lachlan Marnoch. **Status:** not asked.

> Three HAWK-I Ks magnitudes in Shannon et al. (2025, PASA, photometry table of the appendix) look too bright next to other data of the same galaxies (all AB, corrected for Galactic extinction):
>
> | FRB | HAWK-I Ks | VISTA Ks | Other bands |
> |---|---|---|---|
> | 20230526A | 17.13 ± 0.15 | 19.08 ± 0.19 | DES z = 19.90, VISTA J = 19.24 |
> | 20240310A | 18.51 ± 0.07 | 19.36 ± 0.18 | VISTA J = 19.28, H = 19.27 |
> | 20230708A | 18.75 ± 0.12 | none | DES z = 22.32 |
>
> 1. Are these Ks magnitudes right? For 20230526A the difference (1.95) is close to the Vega to AB offset in Ks (1.85).
> 2. Gordon et al. (2025, ApJ 993, 119, Table 3) derive log M* = 10.73 for 20230526A and 9.97 for 20240310A from these magnitudes. With the VISTA Ks we get about 9.96 and 9.64. Should the masses be revised?
> 3. Table 3 also has K-band masses for 20240312D and 20240525A, but Tables 1 and 2 list no K image for them. Which K magnitudes were used?

**Answer:**

## 4. Errors of the stellar masses in Gordon et al. (2025)

**For:** Alexa Gordon. **Status:** not asked.

> Table 3 of Gordon et al. (2025, ApJ 993, 119) gives log M* without errors for the 18 hosts marked "This Work". Footnote 22 says that the scatter of the mass-to-light relation is about 0.1 to 0.3 dex. In the FRB Repo we use an error of 0.3 dex for these masses.
>
> 1. Is 0.3 dex a fair error for the 17 masses from the *K* band?
> 2. The mass of 20241027B (11.55) is from Prospector. What is its error from the fit?

**Answer:**

## 5. The photometric redshift of FRB 20230503E

**For:** Inés Pastor-Marazuela. **Status:** not asked.

> Pastor-Marazuela et al. (2026, MNRAS 545, staf2144) gives two photometric redshifts for the host of FRB 20230503E:
>
> | Where | z_phot |
> |---|---|
> | Tables 1 and D1 | 0.32 ± 0.15 |
> | Section 4.1.4 and Table D3 | 0.29 ± 0.26 (CIGALE) |
>
> Section 4.1.4 also says that the region is masked in DESI-DR10, and that there is no spectroscopic or photometric redshift constraint for this galaxy.
>
> 1. Where does 0.32 ± 0.15 come from, and which of the two values should we use?
> 2. Is there a spectroscopic redshift by now?

**Answer:**

## 6. Nebular SFRs and a metallicity in Muller et al. (2026)

**For:** August Muller. **Status:** not asked.

> The nebular SFRs in Table 3 of Muller et al. (2026, ApJ 1001, 118) seem to be too low by a factor (1+z)². With the Hα fluxes of Table 2, the WMAP9 cosmology and SFR = 7.94e-42 × L(Hα), we get the published values if we use the comoving distance, but not with the luminosity distance:
>
> | FRB | z | Table 3 | Comoving distance | Luminosity distance |
> |---|---|---|---|---|
> | 20240201A | 0.0427 | 0.106 | 0.106 | 0.115 |
> | 20230708A | 0.1050 | 0.0262 | 0.0262 | 0.0320 |
> | 20230526A | 0.1570 | 0.359 | 0.359 | 0.481 |
> | 20220725A | 0.1926 | 3.97 | 3.98 | 5.66 |
> | 20220105A | 0.2784 | 0.425 | 0.425 | 0.694 |
> | 20230902A | 0.3619 | 0.72 | 0.72 | 1.34 |
> | 20231230D | 0.505 | 2.00 | 2.00 | 4.53 |
>
> 1. Which relation and which distance were used for these SFRs? If it was the comoving distance, is an erratum planned?
> 2. The limit of 20220918A is < 0.09 in Table 3, but we get < 0.07 in the same way. Is it computed differently?
> 3. For 20230708A, Section 3.1 gives O3N2 ≥ 0.6 and N2 ≤ −0.4. From Table 2 we get O3N2 ≥ 1.6 and N2 ≤ −1.0. Which are right?
> 4. Since [N II] is an upper limit, both methods give an upper limit on its metallicity (about 8.2 and 8.3). Where does the lower limit of 8.0 come from?

**Answer:**

## 7. Dust and metallicities in Ibik et al. (2024)

**For:** Adaeze Ibik. **Status:** not asked.

> These questions are on Table 3 and Section 3.2 of Ibik et al. (2024, ApJ 961, 99), and on the metallicity of the host of FRB 20190417A in the later paper.
>
> 1. **Dust.** The paper finds no significant additional extinction in the hosts. But the Hα and Hβ fluxes of Table 3 give ratios well above 2.86. Are these fluxes right, and should the SFRs have a dust correction? We get, for a Chabrier IMF:
>
> | FRB | Hα/Hβ | A_V | SFR in Table 3 (Hα) | SFR with the dust correction | SFR from the photometry, in Table 3 |
> |---|---|---|---|---|---|
> | 20190110C | 7.5 | 2.7 | 0.1575 | 0.75 | 0.54 |
> | 20191106C | 6.9 | 2.5 | 1.53 | 6.0 | 4.75 |
> | 20200223B | 7.4 | 2.7 | N/A | N/A | 0.59 |
>
> 2. **Metallicity.** The paper uses 12 + log(O/H) = 8.90 + 0.57 × N2, with N2 = [N II]/Hα. In Pettini & Pagel (2004), N2 is the logarithm of this ratio. With the logarithm we get 8.64 for both 20190110C and 20191106C, and not 9.102 and 9.10. Do you agree?
> 3. **FRB 20190417A.** The arXiv version of the later paper gives 12 + log(O/H) = 8.91 with the same formula. With the logarithm we would get about 7.9, which also fits the low stellar mass better. Is that right, and what are the [N II] and Hα fluxes?
>    *(Answered by Moroianu2026, published 2025-12-30: 7.95 ± 0.01; the value in Ibik2024b was a coding error. No need to ask.)*
> 4. **The error of Hα in 20190110C.** Table 3 has 4.8042(8)e-16, an error of 0.02%, but the luminosity and the SFR have errors of about 0.4%. Is it a misprint?

**Answer:**

## 8. Metallicities, line fluxes and an RM in Dong et al. (2026)

**For:** Yuxin Dong. **Status:** not asked.

> These questions are on version 1 of arXiv:2609.28629. I hope they are in time for the published version.
>
> 1. **The gas metallicity of FRB 20250515A.** Table 2 has log(Zgas/Z⊙) = −1.51 from Prospector, which is 12 + log(O/H) = 7.18. Table 3 has 8.612 from O3N2. Its stellar metallicity is −0.15 and its [N II]/Hα is 0.27, so the value of Table 2 seems wrong. Did the fit find a second solution? For the other hosts with a measurement the two tables differ by 0.1 to 0.4 dex, always with Table 2 lower.
> 2. **FRB 20250410E.** Appendix C says that nebular marginalization is not included in its fit. Where do its log(Zgas/Z⊙) in Table 2 and its line fluxes in Table 3 come from? And is its Hβ a detection (0.066 ± 0.009), or a limit? The note of Table 3 can be read both ways.
> 3. **The scaling of the line fluxes.** Are the fluxes of Table 3 scaled to the photometry, or are they those in the slit? From Hα, with the Balmer decrement and a Chabrier IMF, we get SFRs of 0.050 for FRB 20250227A and 0.073 for FRB 20250515A. Table 2 has 0.51 and 0.42.
> 4. **The errors of 12 + log(O/H)** in Table 3 are 0.001 to 0.012. With the flux errors of the same table we get 0.006 to 0.017 from a Monte Carlo. Are they perhaps too small?
> 5. **The RM of FRB 20220529A** in Table 4 is −0.4 ± 22.6. Note a says that it is the median of the absolute values, but that cannot be negative. Is it the median of the values with their sign?

**Answer:**

## 9. Line fluxes of FRB 20190520B in Chen et al. (2025)

**For:** Xiang-Lei Chen, Chao-Wei Tsai. **Status:** not asked.

> These questions are on the host of FRB 20190520B in Chen et al. (2025, ApJ 982, 203). We would like to add the line fluxes of Table 1 to the public FRB repository, which holds fluxes corrected for the extinction of the Milky Way only.
>
> 1. **Which correction do the fluxes of Table 1 have?** Section 4.1 says that they are corrected for Galactic extinction, and that the host has A_V = 1.24 ± 0.31 from Hα/Hβ. But Table 1 gives Hα/Hβ = 7.0/2.5 = 2.8, which means no dust. An A_V of 1.24 needs a ratio of about 4.2. Also, the Hα flux of Table 1, with no further correction, gives the luminosity (1.305e41 erg/s), the SFR (0.70 Msun/yr) and the Hα surface brightness (2.61e-15 erg/s/cm²/arcsec²) that the paper calls corrected for extinction. Are the fluxes of Table 1 already corrected for the dust of the host?
> 2. **If they are,** could you send us the fluxes and errors, and the limit on Hγ, corrected for the Milky Way only? And which extinction law and R_V did you use for the host? **If they are not,** where does A_V = 1.24 come from?
> 3. **The [N II] lines.** Table 1 has [N II] 6548 = 0.3 ± 0.1 and [N II] 6584 = 0.2 ± 0.1. The second should be about three times the first. Are the two values swapped, or is this only the noise?
> 4. **The stellar mass.** The paper gives (6.2 ± 0.8)e8 Msun, which is 8.79 in log, and also log M* = 8.9 ± 0.1. Which one should we use?

**Answer:**

## 10. Line fluxes of NGC 3252 in Bhardwaj et al. (2021)

**For:** Mohit Bhardwaj. **Status:** not asked.

> These questions are on the host of FRB 20181030A, NGC 3252, in Bhardwaj et al. (2021, ApJL 919, L24). We are adding the line fluxes of Table 9 to the public FRB repository, which holds fluxes corrected for the extinction of the Milky Way only. Table 9 has them corrected with A_V = 1.3 ± 0.2, from Hα/Hβ.
>
> 1. **Was the spectrum corrected for the Milky Way before A_V was measured?** The paper says so for the photometry, but not for the spectrum. In other words, does A_V = 1.3 include the Milky Way (about 0.3), or is it only the dust in NGC 3252?
> 2. **Could you send us the measured fluxes and errors** of the integrated spectrum, before any dust correction? For now we undo the correction with A_V = 1.3, the law of Cardelli et al. (1989) and R_V = 3.1. If A_V includes the Milky Way, this gives the following fluxes, corrected for the Milky Way only (1e-15 erg/s/cm²). Do they look right?
>
> | [O II] 3727 | Hβ | [O III] 5007 | Hα | [N II] 6583 | [S II] 6717 | [S II] 6731 |
> |---|---|---|---|---|---|---|
> | 33.3 | 10.8 | 8.69 | 42.6 | 12.0 | 9.20 | 6.84 |

**Answer:**

## 11. The Hα flux of the host of FRB 20240312D in Jahns-Schindler et al. (2026)

**For:** Joscha Jahns-Schindler, Nicolas Tejos. **Status:** not asked.

> These questions are on the host of FRB 20240312D in Jahns-Schindler et al. (2026, MNRAS 554, stag2241). We are adding its Hα flux from MUSE, (5281 ± 6)e-17 erg/s/cm² (Section 4.1.4), to the public FRB repository. We compute an SFR of 1.65 Msun/yr from it, for a Chabrier IMF.
>
> 1. **Is this flux corrected for the extinction of the Milky Way?** With E(B−V) = 0.029 the correction would be about 7%.
> 2. **Could you send us the Hβ flux of the whole galaxy,** summed over the same spaxels? With it we could correct the SFR for the dust in the host. The fluxes of [N II], [O III] and [S II] would be welcome too.
> 3. **The SFR of 2 ± 0.06 Msun/yr from the GALEX near-UV flux:** is it corrected for dust, in the Milky Way or in the host?

**Answer:**

## 12. The Hα flux of the host of FRB 20220912A in Ravi et al. (2023)

**For:** Vikram Ravi. **Status:** not asked.

> This question is on the host of FRB 20220912A, PSO J347.2702+48.7066, in Ravi et al. (2023, ApJL 949, L3). We are adding its Hα flux, (1.23 ± 0.05)e-15 erg/s/cm² (Section 3.1), to the public FRB repository, which holds fluxes corrected for the extinction of the Milky Way only.
>
> 1. **Is this flux corrected for the extinction of the Milky Way?** With E(B−V) of about 0.2 the correction would be a factor of about 1.6.
> 2. **Is it also corrected for the dust in the host** (A_V = 0.5)?

**Answer:**
