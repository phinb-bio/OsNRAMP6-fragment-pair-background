# High ipTM for protein fragment pairs is a geometric artefact: a preregistered background distribution from 24 polytopic plant transporters

**Nguyen Bang Phi**

Institute of Green and Sustainable Technology, Thu Dau Mot University, Ho Chi Minh City, Vietnam

Correspondence: phinb@tdmu.edu.vn · ORCID 0000-0002-9385-312X

Running head: Fragment-pair ipTM is a geometric artefact

---

## Abstract

AlphaFold-Multimer is increasingly used to argue that two protein fragments — alternative-splicing isoforms, split constructs, domain pairs — physically associate, with a high interface predicted TM-score (ipTM) offered as the evidence. Whether a high ipTM for a fragment pair carries information has not been measured against a matched background. We co-folded the two OsNRAMP6 isoforms that have been proposed to reconstitute a functional rice metal transporter, alongside a background of 24 reviewed plant transporters, each with exactly twelve annotated transmembrane helices and each cut into two fragments at the same fractions of chain length as the real isoform pair. The decision rule was fixed before any structure was predicted. All 24 background fragment pairs reached ipTM at least 0.60 and 9 of 24 (37.5%) exceeded 0.75, while 21 of 24 (87.5%) fell below the pDockQ2 value corresponding to an acceptable interface. The real isoform pair sat at the 70.8th percentile of this background on both metrics, and an arbitrary cut of OsNRAMP6 itself outscored it on every interface metric. For fragment pairs of polytopic transporters, a high ipTM is the default outcome of the cut geometry rather than evidence of interaction.

**Keywords:** AlphaFold-Multimer; ipTM; pDockQ2; protein fragment complementation; negative controls

---

## 1 Introduction

AlphaFold and its multimer extension have changed what counts as accessible structural evidence (Jumper et al., 2021; Evans et al., 2021), and ColabFold has put the same pipeline within reach of any laboratory with a single consumer GPU (Mirdita et al., 2022). A consequence is that structure prediction is now used not only to model complexes that are known to exist, but to decide whether a complex exists at all. Protein–protein interaction screens built on AlphaFold-Multimer are now routine (Kim et al., 2024; Bellinzona et al., 2024), and in every such screen the entire inferential weight rests on a confidence metric: the interface predicted TM-score (ipTM), the predicted aligned error (PAE) across chains, or a predicted DockQ score. Schmid and Walter (2025) have shown that standard AlphaFold-Multimer confidence metrics do not reliably separate genuine interactions from false positives at proteome scale, and Genz et al. (2025) reached a similar conclusion in a systematic assessment of scoring metrics for AlphaFold2 and AlphaFold3 complexes.

One application of this approach deserves separate scrutiny: co-folding two **fragments of the same protein**. This arises whenever the biological question concerns alternative-splicing isoforms, split or truncated constructs, or the two halves of an internally duplicated fold. The situation differs from ordinary docking in a way that is easy to overlook. The two chains submitted to the model are pieces of a single polypeptide whose intact form the network has, in all likelihood, seen during training. The model is therefore not being asked to discover an interface; it is being asked, in effect, to put back together something it already knows. Zhu et al. (2023), in the paper that introduced pDockQ2, observed exactly this once in passing: AlphaFold-Multimer returned a confident dimer interface for pantoate kinase when the authors cut its tetramer along the substrate-binding site. The observation was anecdotal and was not pursued.

What has not been measured is how high the confidence metrics climb for *arbitrary* fragment pairs cut with the same geometry. Without that background distribution, a reported ipTM of 0.8 for an isoform pair cannot be interpreted: it may indicate association, or it may be what the method returns for any two pieces of any polytopic membrane protein. The difference is the difference between a result and an artefact.

We encountered this problem in a concrete biological setting. The rice gene *OsNRAMP6* (RAP-DB Os01g0503400; RGAP LOC_Os01g31870; UniProt Q5QN13, where the entry is labelled "Nramp4") produces several transcripts by alternative splicing (Campo et al., 2013). Peris-Peris et al. (2017) characterised a 550-residue long isoform and a 210-residue short isoform, showed that both complement iron and manganese uptake defects in yeast, and proposed in their Discussion that the short isoform "may form a dimer or multimer" to be functional. The proposal is structurally motivated. NRAMP transporters adopt a LeuT-like fold built from two inverted five-helix repeats, and the metal-coordinating site is formed jointly by TM1 and TM6 (Ehrnstorfer et al., 2014; Bozzi et al., 2019; Ray et al., 2023). In OsNRAMP6 the corresponding residues are D88 and N91 on TM1 and S260 and V263 on TM6. A short isoform ending inside TM5 carries the TM1 half of the site and not the TM6 half; a longer internal isoform spanning TM3 to TM10 carries the TM6 half and not the TM1 half. Complementation between the two would restore a complete site. Against this, the prior from structural biology is unfavourable: both ScaDMT and EcoDMT are monomeric in solution, and the two-fold symmetric dimer seen in the ScaDMT crystal is an artefact of the crystallisation nanobody (Ehrnstorfer et al., 2014, 2017). The question has stood open since 2013 and has not been answered experimentally (Campo et al., 2013; Peris-Peris et al., 2017; Mani and Sankaranarayanan, 2018).

Here we report two things. First, a preregistered co-folding test of the OsNRAMP6 isoform pair that failed, and failed in an instructive way: an arbitrary cut of the same protein scored better than the real isoform pair on every interface metric. Second, the background distribution that explains why, built from 24 unrelated plant transporters cut at identical fractions of chain length. The background turns out to be the more generally useful result.

## 2 Materials and methods

### 2.1 Gene, isoforms and metal-site residues

Nomenclature for this locus is inconsistent across databases, and we fix it explicitly. The plant literature calls Os01g0503400 / LOC_Os01g31870 *OsNRAMP6* (Campo et al., 2013; Peris-Peris et al., 2017; Mani and Sankaranarayanan, 2018). The corresponding UniProt entry, Q5QN13, is labelled "Nramp4". We use the accession Q5QN13 with the name OsNRAMP6 throughout.

Three annotation sources describe this locus and they do not agree, so we state each explicitly. UniProt Q5QN13 annotates four isoforms, of 550, 390, 251 and 210 residues. RAP-DB, as served by Ensembl Plants (build RAP2022-09-01), annotates five transcripts encoding 550, 390, 210, 126 and 109 residues. RGAP/MSU lists eight transcript variants encoding five distinct proteins, of 550, 390, 353, 251 and 210 residues (Phi et al., 2021). The 550-, 390- and 210-residue forms are common to all three sources. The 251-residue form is annotated by UniProt and RGAP but not by RAP-DB; the 353-residue form is RGAP-only; and the 126- and 109-residue forms are RAP-DB-only.

Five isoforms were modelled (Fig. 1A): the three forms common to all sources, plus the 251-residue form (UniProt and RGAP) and the RGAP-only 353-residue form, which between them span the two halves of the metal-binding site. The two short RAP-DB-only transcripts (126 and 109 residues) were not modelled; both are shorter than any isoform retaining a complete half-site. In the residue numbering of the 550-residue form: l-NRAMP6 spans residues 1–550; NRAMP6-390 spans 1–379; NRAMP6-353 spans 140–453; NRAMP6-251 spans 140–379; and s-NRAMP6 comprises residues 1–203 followed by seven novel C-terminal residues generated by mis-splicing of intron 6 (Peris-Peris et al., 2017).

Transmembrane helix boundaries were taken from the twelve manually curated TRANSMEM features of Q5QN13. Metal-coordinating residues were assigned by positional homology with ScaDMT, where D49 and N52 (TM1) and A223 and M226 (TM6) coordinate the ion (Ehrnstorfer et al., 2014); the equivalent OsNRAMP6 positions are D88 and N91 on TM1 and S260 and V263 on TM6.

The pair selected for the main test was NRAMP6-353 plus s-NRAMP6, because between them they carry both halves of the metal site. We note explicitly that this is **not** a clean complementary split: residues 140–203, sixty-four residues, are present in both chains (Fig. 1A). This overlap is a property of the real isoforms and was reproduced in every background job.

### 2.2 Background set

The background set was assembled by deterministic rules fixed in advance:

1. UniProt Swiss-Prot reviewed entries, Viridiplantae (taxon 33090), 500–620 residues, with transmembrane annotation.
2. Retain entries with at least ten annotated transmembrane helices.
3. Exclude any protein of the NRAMP/SLC11 family, checked against the UniProt SIMILARITY and InterPro annotations rather than inferred from the protein name.
4. Exclude subunits of obligate multi-chain complexes (names containing *subunit*, *oxidoreductase chain*, *cytochrome c oxidase*, *photosystem*, *ATP synth*), whose fragments might associate for genuine biological reasons rather than through the reassembly artefact under study.
5. Sort by |number of TM helices − 12|, then by accession, and take the first 24.

Rule 3 removed one candidate that had entered on its name alone: Q6ZG85 (NRAT1_ORYSJ), whose UniProt annotation places it in the NRAMP (TC 2.A.55) family. It was replaced by the next candidate in order. This substitution was made before any structure was predicted.

The resulting set (Table 1) comprises 24 proteins with **exactly twelve** annotated transmembrane helices each, 501–597 residues, drawn from twelve transporter families (GPH cation symporters, several MFS branches, PiT, CPA2/KEA, MATE, NCS2, SLC13/DASS and PC-esterase), and containing no NRAMP protein.

### 2.3 Cut geometry

Each background protein was cut into two fragments at the same fractions of chain length as the real isoform pair (Fig. 1B). For the 550-residue reference, fragment A corresponds to residues 140–453 and fragment B to residues 1–203, that is, fractions 0.2527–0.8236 and 0–0.3691, with an overlap of 0.1164 of chain length. Applying these three fractions to each background protein preserves both the relative fragment lengths and the overlap. Resulting job sizes were 471–561 residues, against 563 residues for the main test.

### 2.4 Structure prediction

All predictions used ColabFold 1.6.3 with AlphaFold2-Multimer v3 (Mirdita et al., 2022; Evans et al., 2021), with `--num-recycle 3 --num-models 3 --num-seeds 1 --model-type auto --rank multimer --use-gpu-relax`, on a single NVIDIA T4 GPU. Multiple sequence alignments were generated by the public ColabFold MMseqs2 server. For each job, all reported values are those of the top-ranked (`rank_001`) model.

Alongside the main test, three controls were run: `ctrl_split_275`, the 550-residue chain cut arbitrarily at residue 275 into two fragments; `ctrl_PIP2_frag`, two fragments of an unrelated rice aquaporin (OsPIP2;5); and `neg_210_plus_PIP2`, the short isoform together with an intact unrelated protein, as a negative control for the run as a whole.

### 2.5 Metrics

Four quantities were recorded per job. ipTM and pTM were taken from the ColabFold score file. Interface residues were defined as residues within 10 Å of any residue of the partner chain; interface pLDDT is the mean pLDDT over those residues, and interface PAE is the mean predicted aligned error over inter-chain interface residue pairs. pDockQ2 was read from the ColabFold log.

The quality bands used for pDockQ2 require a note, because they do not originate with pDockQ2. Basu and Wallner (2016) optimised three cut-offs on the DockQ score that reproduce the CAPRI classification: 0.23 separates incorrect from acceptable models, 0.49 acceptable from medium, and 0.80 medium from high. pDockQ2 is a sigmoid fitted to predict DockQ_i (Zhu et al., 2023) and therefore inherits those bands; Zhu et al. themselves use min pDockQ2 > 0.23 as their confidence criterion. We use 0.23 in the same sense throughout: the value at which a predicted interface would be called acceptable.

### 2.6 Preregistration and decision rule

Two preregistration documents were written and frozen before the corresponding runs.

For the main test, the thresholds were: ipTM ≥ 0.75 confident, 0.50–0.75 weak, < 0.50 failing; interface pLDDT ≥ 70; interface PAE ≤ 10 Å; Cα distance N91–S260 ≤ 9 Å (6.0 Å in the intact monomer). Two conditions were declared in advance that would invalidate the test: the negative control reaching ipTM ≥ 0.50 would void the run, and `ctrl_split_275` reaching ipTM ≥ 0.75 would mean the design could not support the hypothesis.

For the background, the decision rule was stated before any background structure was predicted. Writing P for the percentile of the isoform pair within the 24 background values: the isoform pair is **exceptional** if P ≥ 90 on both ipTM and pDockQ2; there is **no signal** if P ≤ 50 on either; otherwise the result is **inconclusive** and percentiles are reported without further interpretation. Interface pLDDT and interface PAE were declared descriptive and not used in the decision. A written prediction was recorded in advance: that the isoform pair would fall below the 50th percentile on pDockQ2. The stopping rule was that analysis would proceed with whatever jobs completed, and that the decision to stop would depend only on elapsed time and compute, never on values already seen; fewer than 15 completed jobs would be reported as underpowered.

### 2.7 Software and reproducibility

Percentiles, threshold counts and correlations were computed in Python 3 with NumPy and pandas; figures were drawn with Matplotlib. Background results were written directly to persistent storage so that runtime interruptions cost time but not data. Percentiles are reported with the mid-rank convention; one-sided empirical *p* is the proportion of background values greater than or equal to the test value.

## 3 Results

### 3.1 Every fragment pair scored high; the arbitrary cut scored highest

The main test, `dim_353_plus_210`, returned ipTM 0.810, interface pLDDT 73.4, interface PAE 11.7 Å and pDockQ2 0.175, over an interface of 214 + 109 residues (Fig. 2, Table 2). Against the preregistered thresholds it passed on ipTM and interface pLDDT, passed on the Cα N91–S260 distance (5.5 Å, tighter than the 6.0 Å of the intact monomer), and **failed** on interface PAE.

The negative control behaved as required: two intact unrelated chains gave ipTM 0.187 with an interface of only 7 + 8 residues, so the run was valid. The two fragment controls did not. Two fragments of an unrelated aquaporin reached ipTM 0.821. More decisively, `ctrl_split_275` — the same OsNRAMP6 chain cut at an arbitrary position with no biological meaning — reached ipTM 0.773, above the preregistered 0.75, and **exceeded the real isoform pair on every interface quality measure**: interface pLDDT 83.1 against 73.4, interface PAE 7.2 Å against 11.7 Å, pDockQ2 0.481 against 0.175, and consistency across models of 3/3 above 0.75 against 1/3.

The preregistered invalidation condition had therefore fired. The real isoform pair was the *weakest* of the three fragment pairs on interface quality, despite ranking second on ipTM. The line separating the data was not "complementary isoforms" against "non-complementary", but **fragments against intact chains**: three fragment pairs at ipTM 0.773–0.821, two intact chains at 0.187.

The Cα N91–S260 distance of 5.5 Å, which in isolation looks like independent support for a reconstituted metal site, must be read in this light. It is what happens when the model rebuilds an intact protein from two of its own pieces.

### 3.2 The background distribution

All 24 background fragment pairs completed. Nineteen finished in the main pass; five were lost when the public MSA server returned fetch errors, which `colabfold_batch` skips silently without emitting a failure line, and were recovered by re-running the batch, which skips queries that already have output. No job was excluded on the basis of its values. Total compute was approximately 6.5 hours of T4 GPU time.

The background is summarised in Fig. 3 and Table 3. On ipTM it ranges from 0.613 to 0.847 with a median of 0.732. On pDockQ2 it ranges from 0.012 to 0.851 with a median of 0.079. Interface pLDDT ranges from 55.8 to 95.0 (median 71.6) and interface PAE from 2.9 to 18.8 Å (median 11.4 Å).

The ipTM figures deserve to be stated plainly. **Every one of the 24 arbitrary fragment pairs reached ipTM ≥ 0.60. Fifteen of 24 (62.5%) reached ≥ 0.70, and nine of 24 (37.5%) reached ≥ 0.75** — the threshold we had declared, in advance and in line with common practice, as indicating a confident interface. These are pairs of fragments from unrelated transporters, cut at a position chosen for no reason except that it matched our isoform geometry. For such pairs, a high ipTM is the ordinary outcome.

### 3.3 The isoform pair is unexceptional

Within this background the isoform pair sits at the **70.8th percentile on ipTM and the 70.8th percentile on pDockQ2** (rank 8 of 25 on both; one-sided empirical *p* = 7/24 = 0.292 on both). On the descriptive metrics it sits at the 58.3rd percentile for interface pLDDT and the 60.4th for interface PAE.

Applying the preregistered rule without modification: P = 70.8 does not reach 90 on both metrics, and does not fall to 50 or below on either. The declared conclusion is therefore **inconclusive**, and we report the percentiles without further interpretation.

Our written-in-advance prediction — that the isoform pair would fall below the 50th percentile on pDockQ2 — was **wrong**. It sits above the background median. We record this because a preregistration is only worth the discipline it imposes when failed predictions are reported alongside successful ones.

### 3.4 ipTM and pDockQ2 return opposite verdicts on the same models

The most consequential result is not the percentile but the disagreement between metrics on the identical set of 24 models (Fig. 4).

By ipTM, 9 of 24 background fragment pairs (37.5%) clear the 0.75 confidence threshold. By pDockQ2, **21 of 24 (87.5%) fall below 0.23**, the value at which a predicted interface would be called acceptable; 2 of 24 lie in the acceptable band 0.23–0.49, none in the medium band 0.49–0.80, and 1 of 24 above 0.80. Seven of the 24 are reported as confident by ipTM and as not acceptable by pDockQ2 — the quadrant in which a fragment-pair study reporting ipTM alone would publish a false positive. Fourteen fall below both thresholds, two clear both, and one clears pDockQ2 only.

Within the background the two metrics correlate only moderately (Pearson *r* = 0.580; Spearman *ρ* = 0.639), so the discordance is systematic rather than noise. Which metric an author chooses to report therefore determines what the paper concludes.

Placed against these bands, the main test and its control separate further: the real isoform pair at pDockQ2 0.175 lies **below** the acceptable boundary, whereas the arbitrary cut at 0.481 lies within the acceptable band and close to the medium boundary.

### 3.5 Reproducibility

The key values were stable across two independent runs on different runtimes and days. The main test gave per-model ipTM of 0.810 / 0.722 / 0.669 in the final run against 0.811 / 0.723 / 0.698 in an earlier one; the negative control gave 0.187 / 0.181 / 0.154 against 0.182 / 0.181 / 0.162. The separation between 0.19 and 0.8 is therefore real and not sampling noise.

Monomer predictions, run separately, gave pLDDT 94.1 and pTM 0.867 for NRAMP6-353, 93.4 and 0.839 for NRAMP6-251, 86.6 and 0.798 for NRAMP6-390, and 79.1 and 0.550 for s-NRAMP6: the short isoform is the least confidently folded of the set.

## 4 Discussion

### 4.1 Why the artefact arises

The explanation is not mysterious. AlphaFold2 and its multimer variant were trained on intact structures, and the intact l-NRAMP6 fold — like the folds of all 24 background proteins — is represented in that training distribution either directly or through close homologues. Presenting the model with two fragments of such a protein poses a problem it is well equipped to solve: not "do these two chains bind?" but "where did these two pieces come from?". The interface that results is the protein's own interior. Its geometry is correct, its predicted local confidence is high, and none of that constitutes evidence that the two fragments associate as separate molecules *in vivo*.

Zhu et al. (2023) saw a single instance of this when a tetramer cut along its active site was returned as a confident dimer. Our contribution is to show that the behaviour is not exceptional but typical, to quantify it against a matched background, and to show that the two most widely used confidence metrics disagree about it in a systematic direction.

### 4.2 What this means for practice

Three recommendations follow.

First, **any study that uses the confidence of a co-folded fragment pair as evidence of interaction must report a background distribution generated with the same cut geometry.** Random intact protein pairs, the usual negative control in AlphaFold-based interaction screens, do not serve this purpose: as our negative control shows, two intact unrelated chains score around 0.19, nowhere near the fragment-pair range. The relevant null is not "unrelated proteins" but "arbitrary fragments of a protein of the same class".

Second, **ipTM alone is insufficient for fragment pairs, and pDockQ2 should be reported beside it.** On our background these two metrics disagree on 8 of 24 models and would support opposite conclusions in 7 of them. This does not establish that pDockQ2 is correct and ipTM wrong — we have no experimental structures for these artificial fragment pairs and so no ground truth — but it does establish that a single metric cannot bear the inferential weight that fragment-pair studies routinely place on it.

Third, **an arbitrary-cut control of the protein under study is cheap and highly diagnostic.** In our case a single additional job, `ctrl_split_275`, was enough to show that the design could not distinguish the hypothesis from the artefact. It cost roughly fifteen minutes of GPU time.

### 4.3 What this means for OsNRAMP6

Our result is not evidence against the complementation hypothesis. It is evidence that co-folding cannot test it. The hypothesis raised by Peris-Peris et al. (2017) remains open, as it has been since it was first posed, and the structural prior from monomeric bacterial NRAMPs (Ehrnstorfer et al., 2014, 2017) continues to weigh against it. Answering it will require evidence that co-folding cannot supply: co-expression of the two isoforms in the same cells and tissues, conservation of the intron-6 mis-splicing event across the Poaceae, and a direct interaction assay such as bimolecular fluorescence complementation. We note that the regulatory layer around this locus is known not to be conserved — miR7695 is detectable only in *Oryza*, and within *O. sativa* only in japonica (Campo et al., 2013) — so the conservation question must be asked of the splicing event itself rather than of its miRNA regulation.

### 4.4 Limitations

The background comprises 24 proteins, which gives a percentile resolution of about four percentage points; a larger set would narrow the confidence intervals on every proportion we report. All background proteins are plant polytopic transporters with exactly twelve transmembrane helices, matched deliberately to the case under study, so the quantitative values should not be extrapolated to soluble or multi-domain proteins without a corresponding background of their own. All proteins were folded without a membrane, a limitation shared equally by the background and the test, so the relative comparison stands even though the absolute values may not. Some background proteins may oligomerise naturally; this would raise the background and therefore makes it *harder*, not easier, to call the isoform pair exceptional — a conservative bias relative to the hypothesis. Finally, our results apply to AlphaFold2-Multimer; whether AlphaFold3 (Abramson et al., 2024) and related models behave the same way is an open and testable question.

## 5 Conclusion

For co-folded fragment pairs of polytopic membrane transporters, a high ipTM is what the method returns by default. In a background of 24 unrelated plant transporters cut at matched fractions of chain length, every pair reached ipTM ≥ 0.60 and more than a third exceeded the conventional 0.75 confidence threshold, while almost nine in ten fell below the pDockQ2 value corresponding to an acceptable interface. The two metrics therefore return opposite verdicts on the same models. The OsNRAMP6 isoform pair, which motivated the analysis, is unexceptional within this background, and an arbitrary cut of the same protein outperforms it. Fragment-pair confidence scores reported without a matched background cannot distinguish interaction from reassembly.

## Data availability

The locked background set, the preregistration documents, the ColabFold notebooks for every run including the superseded versions, the complete per-job interface metric tables and the manuscript figures are available at https://github.com/phinb-bio/OsNRAMP6-fragment-pair-background (CC BY 4.0). All protein sequences are from UniProt under the accessions listed in Table 1.

## Use of artificial intelligence

Claude (Anthropic) was used to assist with code for the prediction pipeline, metric extraction, statistical analysis and figure generation, and to assist with drafting and editing the manuscript text. All computational results were produced by the scripts deposited with the data; the author verified all numerical values, checked every cited reference against its primary source, and takes full responsibility for the content.

## Funding

[To be completed.]

## Conflict of interest

None declared.

## References

Abramson,J. et al. (2024) Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature*, **630**, 493–500. doi:10.1038/s41586-024-07487-w

Basu,S. and Wallner,B. (2016) DockQ: a quality measure for protein–protein docking models. *PLOS ONE*, **11**, e0161879. doi:10.1371/journal.pone.0161879

Bellinzona,G. et al. (2024) Accelerating protein–protein interaction screens with reduced AlphaFold-Multimer sampling. *bioRxiv* preprint. doi:10.1101/2024.06.07.597882

Bozzi,A.T. et al. (2019) Structures in multiple conformations reveal distinct transition metal and proton pathways in an Nramp transporter. *eLife*, **8**, e41124. doi:10.7554/eLife.41124

Bryant,P. et al. (2022) Improved prediction of protein–protein interactions using AlphaFold2. *Nature Communications*, **13**, 1265. doi:10.1038/s41467-022-28865-w (see also Author Correction, doi:10.1038/s41467-022-29480-5)

Campo,S. et al. (2013) Identification of a novel microRNA (miRNA) from rice that targets an alternatively spliced transcript of the *Nramp6* (*Natural resistance-associated macrophage protein 6*) gene involved in pathogen resistance. *New Phytologist*, **199**, 212–227. doi:10.1111/nph.12292

Ehrnstorfer,I.A. et al. (2014) Crystal structure of a SLC11 (NRAMP) transporter reveals the basis for transition-metal ion transport. *Nature Structural & Molecular Biology*, **21**, 990–996. doi:10.1038/nsmb.2904

Ehrnstorfer,I.A. et al. (2017) Structural and mechanistic basis of proton-coupled metal ion transport in the SLC11/NRAMP family. *Nature Communications*, **8**, 14033. doi:10.1038/ncomms14033

Evans,R. et al. (2021) Protein complex prediction with AlphaFold-Multimer. *bioRxiv* preprint. doi:10.1101/2021.10.04.463034

Genz,L.R. et al. (2025) Assessing scoring metrics for AlphaFold2 and AlphaFold3 protein complex predictions. *Protein Science*, **34**, e70327. doi:10.1002/pro.70327

Jumper,J. et al. (2021) Highly accurate protein structure prediction with AlphaFold. *Nature*, **596**, 583–589. doi:10.1038/s41586-021-03819-2

Kim,A.-R. et al. (2024) Enhanced protein–protein interaction discovery via AlphaFold-Multimer. *bioRxiv* preprint. doi:10.1101/2024.02.19.580970

Mani,A. and Sankaranarayanan,K. (2018) In silico analysis of natural resistance-associated macrophage protein (NRAMP) family of transporters in rice. *The Protein Journal*, **37**, 237–247. doi:10.1007/s10930-018-9773-y

Mirdita,M. et al. (2022) ColabFold: making protein folding accessible to all. *Nature Methods*, **19**, 679–682. doi:10.1038/s41592-022-01488-1

Phi,N.B. et al. (2021) Expression profiles of OsNramp6 transcript variants involving in Magnaporthe oryzae resistance and non-resistance of Vietnamese rice cultivars. *European Journal of Plant Pathology*. doi:10.1007/s10658-021-02375-9  <!-- TODO: volume va so trang -->

Peris-Peris,C. et al. (2017) Two NRAMP6 isoforms function as iron and manganese transporters and contribute to disease resistance in rice. *Molecular Plant-Microbe Interactions*, **30**, 385–398. doi:10.1094/MPMI-01-17-0005-R

Ray,S. et al. (2023) High-resolution structures with bound Mn2+ and Cd2+ map the metal import pathway in an Nramp transporter. *eLife*, **12**, e84006. doi:10.7554/eLife.84006

Schmid,E.W. and Walter,J.C. (2025) Predictomes, a classifier-curated database of AlphaFold-modeled protein–protein interactions. *Molecular Cell*, **85**, 1216–1232.e5. doi:10.1016/j.molcel.2025.01.034

Zhu,W. et al. (2023) Evaluation of AlphaFold-Multimer prediction on multi-chain protein complexes. *Bioinformatics*, **39**, btad424. doi:10.1093/bioinformatics/btad424

---

## Figure legends

**Figure 1. The OsNRAMP6 isoforms and the cut geometry applied to the background.**
(**A**) The five isoforms considered, drawn on the residue numbering of the 550-residue form. Boxes are the twelve manually curated transmembrane helices of UniProt Q5QN13; each isoform shows only the helices its residue range covers. The two isoforms co-folded in the main test are highlighted. Ticks above mark the metal-coordinating residues D88 and N91 (TM1) and S260 and V263 (TM6), assigned by positional homology with ScaDMT. The shaded band marks residues 140–203, present in both co-folded chains. (**B**) The same cut expressed as fractions of chain length: fragment A spans 0.2527–0.8236 and fragment B spans 0–0.3691, with an overlap of 0.1164. Each of the 24 background transporters was cut at these identical fractions.
*Alt text:* Two stacked diagrams. The upper shows five horizontal bars representing OsNRAMP6 isoforms with transmembrane helices as boxes. The lower shows two overlapping bars on a 0-to-1 scale representing the cut fractions.

**Figure 2. The main test and its three controls on four interface metrics.**
Values are from the rank_001 model of each ColabFold job. Dashed lines mark the thresholds declared before the run: ipTM 0.75, interface pLDDT 70, interface PAE 10 Å, and pDockQ2 0.23. For interface PAE lower is better; for the other three, higher is better. The arbitrary cut of OsNRAMP6 at residue 275 exceeds the real isoform pair on all four.
*Alt text:* Four horizontal bar charts side by side, each with four bars, showing that the arbitrary cut scores best and the negative control scores lowest.

**Figure 3. The isoform pair within the background distribution.**
Grey dots are the 24 background fragment-pair jobs; the heavy vertical tick is the background median. The solid line marks the real isoform pair, the dashed line the arbitrary cut of OsNRAMP6 at residue 275. (**A**) ipTM. (**B**) pDockQ2. The negative control is not drawn: at ipTM 0.187 and pDockQ2 0.013 it lies below the background range on both axes.
*Alt text:* Two horizontal strip plots showing 24 grey points each, with vertical lines marking the isoform pair and the arbitrary cut.

**Figure 4. ipTM and pDockQ2 return opposite verdicts on the same 24 models.**
Each grey dot is one background fragment-pair job. The vertical dashed line is the ipTM confidence threshold of 0.75 declared before the run; the horizontal dashed line is pDockQ2 0.23, the CAPRI acceptable boundary that pDockQ2 inherits from DockQ. The shaded column is the region ipTM would report as confident. Seven of the 24 background jobs are called confident by ipTM and not acceptable by pDockQ2.
*Alt text:* A scatter plot of pDockQ2 against ipTM with 24 grey points, threshold lines dividing it into quadrants, and two highlighted markers for the isoform pair and the arbitrary cut.

---

## Tables

**Table 1.** The 24 background transporters. All have exactly twelve manually curated transmembrane helices in UniProt and none belongs to the NRAMP/SLC11 family. Family abbreviations, from the UniProt SIMILARITY annotation: MFS, major facilitator superfamily (PHS, phosphate:H+ symporter; SP, sugar porter; NNP, nitrate/nitrite porter; NaAC, sodium/anion cotransporter); GPH, glycoside–pentoside–hexuronide cation symporter; CPA2, monovalent cation:proton antiporter 2; PiT, inorganic phosphate transporter; SLC13/DASS; MATE, multi-antimicrobial extrusion; NCS2, nucleobase:cation symporter 2; PC-esterase.

| Accession | Protein | Organism | Len | TM | Family |
|---|---|---|---|---|---|
| B2CPI6 | Inorganic phosphate transporter 4 | *Petunia hybrida* | 529 | 12 | MFS — PHS |
| B5RHV8 | Inorganic phosphate transporter 4 | *Lotus japonicus* | 528 | 12 | MFS — PHS |
| B5X0N6 | K(+) efflux antiporter 6 | *Arabidopsis thaliana* | 597 | 12 | CPA2 — KEA |
| G7KDA1 | Inorganic phosphate transporter 8 | *Medicago truncatula* | 557 | 12 | MFS — PHS |
| O23492 | Inositol transporter 4 | *Arabidopsis thaliana* | 582 | 12 | MFS — SP |
| O80605 | Sucrose transporter SUC3 | *Arabidopsis thaliana* | 594 | 12 | GPH |
| O82811 | High-affinity nitrate transporter 2.1 | *Arabidopsis thaliana* | 530 | 12 | MFS — NNP |
| P23586 | Sugar transporter 1 | *Arabidopsis thaliana* | 522 | 12 | MFS — SP |
| Q05085 | Protein NRT1/ PTR FAMILY 6.3 | *Arabidopsis thaliana* | 590 | 12 | POT/PTR |
| Q0ILJ3 | Sucrose transporter SUT2 | *Oryza sativa* | 501 | 12 | GPH |
| Q10R54 | Sucrose transporter SUT1 | *Oryza sativa* | 538 | 12 | GPH |
| Q38954 | Inorganic phosphate transporter 2-1, chloroplastic | *Arabidopsis thaliana* | 587 | 12 | PiT |
| Q39228 | Sugar transporter 4 | *Arabidopsis thaliana* | 514 | 12 | MFS — SP |
| Q39231 | Sucrose transporter SUC2 | *Arabidopsis thaliana* | 512 | 12 | GPH |
| Q39232 | Sucrose transporter SUC1 | *Arabidopsis thaliana* | 513 | 12 | GPH |
| Q41364 | Dicarboxylate transporter 1, chloroplastic | *Spinacia oleracea* | 569 | 12 | SLC13/DASS |
| Q494P0 | Inorganic phosphate transporter 1-7 | *Arabidopsis thaliana* | 535 | 12 | MFS — PHS |
| Q4PSF4 | Protein DETOXIFICATION 52 | *Arabidopsis thaliana* | 508 | 12 | MATE |
| Q66GI9 | Probable anion transporter 4, chloroplastic | *Arabidopsis thaliana* | 533 | 12 | MFS — NaAC |
| Q66GQ5 | Protein REDUCED WALL ACETYLATION 3 | *Arabidopsis thaliana* | 540 | 12 | PC-esterase |
| Q69JW3 | Sucrose transporter SUT5 | *Oryza sativa* | 535 | 12 | GPH |
| Q6YK44 | Sucrose transporter SUT4 | *Oryza sativa* | 595 | 12 | GPH |
| Q84MA8 | Adenine/guanine permease AZG2 | *Arabidopsis thaliana* | 530 | 12 | NCS2 — Azg |
| Q8GSG4 | Inorganic phosphate transporter 4 | *Medicago truncatula* | 528 | 12 | MFS — PHS |

**Table 2.** The main test and its three controls. All values are from the rank_001 model.

| Job | ipTM | Interface pLDDT | Interface PAE (Å) | pDockQ2 | Interface residues |
|---|---|---|---|---|---|
| Isoform pair (NRAMP6-353 + s-NRAMP6) | 0.810 | 73.4 | 11.7 | 0.175 | 214 + 109 |
| Arbitrary cut of OsNRAMP6 at residue 275 | 0.773 | 83.1 | 7.2 | 0.481 | 179 + 178 |
| Unrelated fragment pair (OsPIP2;5) | 0.821 | 79.3 | 10.1 | 0.184 | 78 + 114 |
| Negative control (s-NRAMP6 + intact OsPIP2;5) | 0.187 | 63.8 | 18.2 | 0.013 | 7 + 8 |

**Table 3.** The background distribution and the position of the isoform pair within it (n = 24). Percentiles use the mid-rank convention. ipTM and pDockQ2 were the two preregistered decision metrics; interface pLDDT and interface PAE were declared descriptive.

| Metric | Background min | Median | Max | Isoform pair | Percentile |
|---|---|---|---|---|---|
| ipTM | 0.613 | 0.732 | 0.847 | 0.810 | 70.8 |
| pDockQ2 | 0.012 | 0.079 | 0.851 | 0.175 | 70.8 |
| Interface pLDDT | 55.8 | 71.5 | 95.0 | 73.4 | 58.3 |
| Interface PAE (Å) | 2.9 | 11.4 | 18.8 | 11.7 | 60.4 |

## Supplementary material

**Supplementary Table S1.** Per-job interface metrics for all 24 background fragment-pair jobs.

| Accession | ipTM | pDockQ2 | Interface pLDDT | Interface PAE (Å) |
|---|---|---|---|---|
| B2CPI6 | 0.736 | 0.0735 | 70.4 | 11.4 |
| B5RHV8 | 0.748 | 0.0594 | 70.2 | 11.4 |
| B5X0N6 | 0.673 | 0.0396 | 65.4 | 16.9 |
| G7KDA1 | 0.788 | 0.1720 | 75.7 | 10.2 |
| O23492 | 0.694 | 0.0548 | 67.5 | 12.0 |
| O80605 | 0.613 | 0.0456 | 68.5 | 12.8 |
| O82811 | 0.836 | 0.2200 | 75.5 | 10.7 |
| P23586 | 0.671 | 0.0430 | 63.8 | 13.3 |
| Q05085 | 0.683 | 0.0532 | 64.7 | 13.8 |
| Q0ILJ3 | 0.763 | 0.0597 | 71.0 | 11.7 |
| Q10R54 | 0.716 | 0.2080 | 78.0 | 9.4 |
| Q38954 | 0.637 | 0.0914 | 72.4 | 9.5 |
| Q39228 | 0.677 | 0.0663 | 65.4 | 12.1 |
| Q39231 | 0.814 | 0.1670 | 75.0 | 11.3 |
| Q39232 | 0.839 | 0.2150 | 76.7 | 11.0 |
| Q41364 | 0.843 | 0.8510 | 95.0 | 2.9 |
| Q494P0 | 0.729 | 0.0347 | 67.6 | 13.3 |
| Q4PSF4 | 0.847 | 0.3780 | 80.8 | 8.3 |
| Q66GI9 | 0.715 | 0.0272 | 61.9 | 16.0 |
| Q66GQ5 | 0.646 | 0.0117 | 55.8 | 18.8 |
| Q69JW3 | 0.811 | 0.1220 | 73.8 | 11.4 |
| Q6YK44 | 0.662 | 0.2350 | 77.1 | 9.1 |
| Q84MA8 | 0.815 | 0.2070 | 75.6 | 9.9 |
| Q8GSG4 | 0.745 | 0.0840 | 72.1 | 11.1 |

## Figures

*At submission these are uploaded as four separate image files; they are reproduced here for review.*

![](fig1_isoforms_cut_geometry.png)

**Figure 1**

![](fig2_step3_metrics.png)

**Figure 2**

![](fig3_background_distribution.png)

**Figure 3**

![](fig4_metric_discordance.png)

**Figure 4**


---

---

# NOTE TO THE AUTHOR — DELETE BEFORE SUBMISSION

**1. Reference reading status.** Of the works cited, the following were read in full during preparation: Zhu et al. (2023) and Basu and Wallner (2016). The remainder were identified and their DOIs verified against Crossref, and their abstracts read, but their full texts were **not** read during drafting: Jumper et al. (2021), Evans et al. (2021), Mirdita et al. (2022), Bryant et al. (2022), Campo et al. (2013), Peris-Peris et al. (2017) — read in full in an earlier phase of the project, see project notes — Ehrnstorfer et al. (2014, 2017), Bozzi et al. (2019), Ray et al. (2023), Mani and Sankaranarayanan (2018), Kim et al. (2024), Bellinzona et al. (2024), Schmid and Walter (2025), Genz et al. (2025), Abramson et al. (2024). **Read each of these before submission** and confirm that the claim attributed to it is what it says.

**2. Novelty claim.** The statement that no prior work has published a fragment-pair background distribution with matched cut geometry rests on two targeted literature searches, not on a systematic review with a logged search strategy. Run a systematic search before submission.

**3. Statistical power.** n = 24 is the weakest point of the paper and the first thing a referee will attack. The candidate pool already contains 124 screened proteins; extending to n = 50–60 costs roughly 7 further hours of T4 GPU time and would narrow every confidence interval. If you extend, declare the extension in advance and re-analyse the whole set.

**4. Suggested addition.** Binomial confidence intervals for every reported proportion (37.5%, 87.5%, and so on) would strengthen the paper considerably and cost nothing.

**5. Discrepancy corrected.** The step-3a preregistration document states that the background spans 13 transporter families. The verified count from UniProt family annotations is **12**. The manuscript uses 12.

**6. Items still to supply.** Funding statement; whether a co-author should be added; the final GitHub repository URL and its DOI if archived on Zenodo.
