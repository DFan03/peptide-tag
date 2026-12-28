# Gate-1 Engineering Audit — Wave-10O AF3 manifest (2026-12-19)
Manifest: work:<DATA_ROOT>/peptide_tag/runs/wave10o_reharvest_2026-12-19/wave10d_af3_manifest.json (read-only audit; ad-hoc checks run from stdin/tmp, tmp files deleted)

| # | Check | Result |
|---|-------|--------|
| 1 | Schema: dialect=alphafold3, version=2, modelSeeds=[101,202,303]; 152 listed / 152 exist / 152 in assembled_jsons | PASS (0 defects) |
| 1b | `alphafold3.common.folding_input.Input.from_json` (af3 env, same as prior-wave [Validate]) | PASS 152/152 |
| 2 | MSA: unpairedMsa/pairedMsa empty-or-query-only, templates=[] on all chains | PASS (0 defects) |
| 3 | Modes (38 each): holo=[C,T]; apo1x=[C]; apo2x=[C,C]; sel_tag_scr_v2=[C, scramble] same composition, different sequence, len 14 | PASS (0 defects) |
| 4 | Hygiene on 38 Catchers + 38 Tags: 0 Cys, 0 N-X-S/T sequon, 0 furin R-X-[KR]-R, 0 NG/NS in Tag, 0 DG at Asp8, Tag len 14 (38/38), Tag pos 8 = D (38/38), 0 Pro in Tag pos 5-11; manifest idx_k/idx_e residues are K/E in every Catcher (0 mismatches); idx_d=8, chemistry Lys-Asp for all | PASS |
| 5 | Novelty: 38 unique Catchers (0 intra-manifest dups; max intra identity 39.4%); vs 127 unique Catchers from Wave-10B..10N manifests: 0 exact dups, max identity (5-mer Jaccard top-5 -> difflib, over shorter length) 86.5%, 0 pairs >=90% | PASS |
| 6 | FTO vs 64 deduped registry sequences (docs/fto_patent_audit_2026-12-17/*_patented_seqs.json, reused `run_fto_alignment_audit.py` helpers; Markush regex hits = 0) | FLAG (see below) |

## FTO detail
- Catchers vs long (>=60 aa) patented/prior-art: max local-SW identity over shorter length = 37.5% (Spy0128 / Pilin-C; 3 catcher-pairs >=35%, all 36.5-37.5%, i.e. short local fragments of a 280-340 aa pilin — marginal, expected noise level for 104-aa proteins).
- Tags (14 aa) vs short patented tags (best ungapped window): max 40.0% (MYRATVIDAAVRRA vs KTag, 10 aa => 4/10 match); 7 of 38 Tags >=35% (KTag 40.0, PsTag 38.5, BDTag/ReverseTag 35.7). An earlier looser run also found 50.0% ungapped (AVTLILVDAAVKKA vs `SilkCatcher_template_8BDW`, a template entry, not a claimed patent sequence).
- Sequence-identity gate (<35%) is literally exceeded by these short-window tag metrics; this is a statistics-of-short-peptides effect (4/10, 5/13 matches), none >=70% claimed-min identity, 0 Markush hits. PI/Scientist should decide whether the 35% rule applies to ungapped short-tag windows.

## Verdict: ACCEPTED for engineering items 1-5 (152/152 valid, 0 defects). Item 6 = FLAG (not a Gate-1 engineering defect; needs Gate-2/FTO ruling for 7 Tags at 35.7-40%).

## Appendix — flagged IDs (all prefixed `w10d_out_...`; backbone uid = catcher_id minus `w10d_` prefix and `_w10d_N` suffix)
(a) Catchers >=35% local identity vs long patented/prior-art (3 pairs, 2 Catchers):
| catcher_id | patented | local id |
|---|---|---|
| w10d_out_L104_gpu0_b4_inference_samples_w10_backfill_L104_12_generated_prep_w10d_1 | Spy0128 | 37.5% |
| (same) | Pilin-C | 37.5% |
| w10d_out_L104_gpu4_b26_inference_samples_w10_backfill_L104_418_generated_prep_w10d_1 | Pilin-C | 36.5% |

(b) Tags >=35% ungapped-window identity (7 Tags):
| catcher_id | Tag | matched tag (len) | id |
|---|---|---|---|
| w10d_out_L108_gpu2_b24_inference_samples_w10_backfill_L108_428_generated_prep_w10d_5 | MYRATVIDAAVRRA | KTag (10) | 40.0% |
| w10d_out_L104_gpu3_b3_inference_samples_w10_backfill_L104_186_generated_prep_w10d_5 | MKKITFVDVLIKKL | PsTag (13) | 38.5% |
| w10d_out_L108_gpu3_b8_inference_samples_w10_backfill_L108_327_generated_prep_w10d_5 | MPLGILVDLAVRRA | Rum2Tag (16) | 35.7% |
| w10d_out_L104_gpu2_b10_inference_samples_w10_backfill_L104_275_generated_prep_w10d_1 | MPRVLFVDAKIKKL | Rum2Tag (16) | 35.7% |
| w10d_out_L104_gpu0_b6_inference_samples_w10_backfill_L104_175_generated_prep_w10d_2 | MIKITILDAEVKKL | BDTag (25) | 35.7% |
| w10d_out_L108_gpu1_b8_inference_samples_w10_backfill_L108_11_generated_prep_w10d_2 | MIKATVLDFRLKSL | BDTag (25) | 35.7% |
| w10d_out_L104_gpu0_b2_inference_samples_w10_backfill_L104_381_generated_prep_w10d_3 | KKRVKIVDLAIKKI | ReverseTag (25) | 35.7% |
