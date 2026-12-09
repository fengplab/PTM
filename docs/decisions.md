# Decisions

Scientific and infrastructure choices, with who made them and when.

## 2026-11-25 (user)

- **Datasets:** the 9 PRIDE accessions in `assets/accessions.txt`. Synapse
  datasets (syn10183279, syn21441875) excluded for now.
- **Modifications searched:**
  - deamidation (N, Q, +0.984016). Caveat: largely introduced during sample
    preparation; not interpretable as biology on its own.
  - methylation (+14.01565)
  - acetylation (+42.010565)
  - phosphoribosylation (+212.0086, C5H9O7P), residues S, R, E, D, K, C, H
  - ADP-ribosylation (+541.0611), residues S, R, E, D, K, C, H
  - Methylation: mono-, di- and tri-methyl on K and R (user, 2026-11-25).
  - Acetylation: K and protein N-termini (user, 2026-11-25).
  - TMT datasets: a lysine that is acetylated, di- or tri-methylated,
    ADP-ribosylated or phosphoribosylated has no free amine, so it cannot carry
    a TMT tag; monomethyl-K still can. The search must therefore not force TMT
    on every K. Approach to be set out in the search-step plan.
  - Trimethyl (+42.04695) and acetyl (+42.01057) differ by 0.036 Da. They can
    be told apart only with a tight precursor tolerance (about 36 ppm at
    1000 Da); results for these two are reported with that caveat.
- **Search engine:** MSFragger / FragPipe. Licence key supplied by the user at
  run time; never committed.
- **Targets:** `assets/target_genes.tsv`: the 8 phosphoribosyltransferases,
  NMNAT1-3, NADSYN1, NMRK1-2, and the de novo kynurenine pathway (TDO2, IDO1,
  IDO2, AFMID, KMO, KYNU, HAAO, ACMSD). Symbols are resolved against the
  search FASTA at run time; a symbol not found is an error.
  The search itself always uses the full human proteome (FDR validity).
- **Storage:** BeeGFS project dir and NFS publish dir in
  `conf/params_cluster.yaml`. 5 TB hard cap on BeeGFS across all projects.

## Step 0 results (from the user's run, 2026-11-25)

Source: `step0/dataset_summary.tsv`, `step0/plan/batch_plan.tsv` (user's laptop).

- 9 datasets, 1007 RAW files, 1.195 TB raw (decimal). All status OK, all `.raw`.
- PXD010603 alone is 0.632 TB raw (53% of the total).
- Batch plan used the default footprint factor 4.0, which is unmeasured.

## 2026-12-09 (user): step 2 search design

Supersedes the modification list of 2026-11-25 where they differ.

- **Database:** UniProt UP000005640, Swiss-Prot reviewed canonical sequences
  only, plus Philosopher's common contaminants and reversed decoys (`rev_`).
  Built once per project (`MAKE_FASTA`); release recorded in
  `*_fasta_info.tsv`.
- **ADP-ribosylation:** dropped. No labile-mode search.
- **Two searches per dataset, each with its own 1% FDR** (`conf/search_mods.tsv`):
  - `common`: acetyl (K, protein N-term), methyl (R; K as methyl+TMT),
    dimethyl (K, R), trimethyl (K only; trimethyl-R dropped), deamidation (N, Q).
  - `phospho`: phospho (S, T, Y), phosphoribosyl +212.00859 on S, T, Y, H, D,
    E, K, R and C (residues from FragPipe's Labile_ADP-ribosylation template),
    GlyGly on K both TMT-labelled and unlabelled.
  - Both: TMT on peptide N-term and on K variable (a modified K cannot carry a
    tag), oxidation on M, carbamidomethyl C fixed when the dataset is alkylated.
  - On a carbamidomethylated C the variable mass is entered relative to the
    fixed mod (phosphoribose on C: 212.00859 - 57.02146 = 154.98713).
- **Templates:** FragPipe 24.0 `TMT10-MS3` / `TMT16-MS3` (ion-trap MS2
  identification). Fragment tolerance from the measured MS2 analyser: ITMS
  0.6 Da, FTMS 20 ppm. Missed cleavages 3. PTMProphet on, with the fragment
  tolerance matched to the analyser (FragPipe's automatic command assumes
  10 ppm, so it is overridden).
- **No TMT quantification** for now. The user will check whether the original
  RTS database included any of these modifications before deciding.
- **Phosphoribose and ubiquitination caveats:** expected to be rare or absent
  in unenriched data; every hit needs its spectra inspected.

### Claude's choices in implementing this (for the user to confirm)

- `search_max_mods` = 5 (template: 3). With TMT on K and on the N-terminus
  variable, the tags count toward the limit; 5 keeps room for about 3
  other modifications on a typical peptide.
- Target report flags sites with localisation below 0.75 (a common PTMProphet
  threshold) but removes nothing.
- MSBooster follows the template (off in TMT16-MS3, on in TMT10-MS3).

### PXD059089 settings (`assets/search_settings.tsv`)

The community SDRF (`PXD059089_community_annotated.sdrf.tsv`) gives the label
as "label free sample" and no alkylation. The PRIDE project record says
TMTpro 16plex, iodoacetamide, LysC then trypsin, RTS-MS3 with FAIMS on an
Orbitrap Fusion Lumos, and the file names (`*_TMT01_01` to `_12`) are 12
fractions of one plex. The PRIDE record is used: label TMTpro (304.207146),
carbamidomethyl C, trypsin rules (cover LysC sites), template TMT16-MS3.
Step 1 measured ion-trap CID MS2 in all 12 files, so fragment tolerance is
0.6 Da. Step 1 also found MS3 scans in all 12 files but no SPS flag in their
filter strings; unresolved, irrelevant to identification.
