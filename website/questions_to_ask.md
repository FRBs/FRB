# Questions to Ask

Questions for authors outside the FRB Repo. Xavier sends them. Each one can be copied into an email as it is. When an answer comes, write it under the question, with the date.

| # | For | About | What waits for the answer |
|---|---|---|---|
| 1 | V. Ravi, M. Sherman, F. Verdi | The sign of the DSA-110 RMs | The 15 RMs of Verdi2026. Perhaps also the 18 RMs of Sherman2024 that are in the Repo |
| 2 | A. Muller | Low Hα/Hβ of 20230526A and 20230708A | Nothing: the fluxes go in as published, and are revised if needed |
| 3 | A. Gordon, R. Shannon, L. Marnoch | HAWK-I Ks of 20230526A, 20230708A and 20240310A, and the stellar masses from them | The stellar mass of 20230526A, which is left out (QI12 in `prompts_ingest.md`), and the three Ks magnitudes, which stay in the JSONs for now (QI13) |
| 4 | A. Gordon | Errors of the stellar masses in Gordon2025 | Nothing: the masses go in with an error of 0.3 dex, and are revised if needed |
| 5 | I. Pastor-Marazuela | The photometric redshift of 20230503E | Nothing: 0.32 ± 0.15 goes in (QI14 in `prompts_ingest.md`), and is revised if needed |
| 6 | S. Bhandari, K. Aggarwal, C. Law | Which galaxy is the host of 20190614D, and its P(O\|x) | P(O\|x) of 20190614D, which stays blank, and the choice of the host (QI16 and QI17 in `prompts_ingest.md`) |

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

## 6. The host galaxy of FRB 20190614D

**For:** Shivani Bhandari, Kshitij Aggarwal, Casey Law. **Status:** not asked.

> Law et al. (2020, ApJ 899, 161) gives two candidate hosts for FRB 20190614D:
>
> | Galaxy | Name | I (observed) |
> |---|---|---|
> | A | J042017.71+734222.9 | 23.09 |
> | B | J042017.87+734224.4 | 24.00 |
>
> Table A2 of Bhandari et al. (2022, AJ 163, 69) has P(O|x) = 0.5825 for this FRB. Its position (65.0743, 73.7068) and magnitude (24.01) are those of galaxy B. The FRB Repo has galaxy A as the host, as in Table 1 of Heintz et al. (2020, ApJ 903, 152). But Appendix A.4 of that paper says that it adopted galaxy B.
>
> 1. What was P(O|x) for galaxy A in the same PATH run?
> 2. Which of the two should the Repo have as the host?

**Answer:**
