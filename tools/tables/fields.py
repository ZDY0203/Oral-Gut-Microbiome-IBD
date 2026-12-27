# Original field => article field. Each short name is scoped to one table.
from source import *
from captions import titles, notes
def pairs(s):return dict(k.split(':',1) for k in s.split())
common=pairs("""usage:analysis_set role:analysis_set modality:assay site:site project:study_id phenotype:diagnosis disease_group:diagnosis Group:diagnosis disease:diagnosis
records:n_records specimen_keys:n_specimens study_person_keys:n_linked_participants unmapped_records:n_unlinked_records
countries:n_countries projects:n_studies Control_including_reference:n_control_incl_reference IBD_including_subtypes:n_IBD
Control:n_control case_n:n_case controls:n_control cases:n_IBD IBD:n_IBD CD:n_CD UC:n_UC IBD_unspecified:n_IBD_unspecified
N:n n_ibd:n_IBD Control_n:n_control CD_n:n_CD stderr:SE se:SE estimate:effect_size ci_low:ci_lo ci_high:ci_hi CI_low:ci_lo CI_high:ci_hi
I2:I2_pct Q_pvalue:Q_p pvalue:p p_raw:p p_value:p p_fdr:p.adj fdr:p.adj q:p.adj FDR:p.adj qvalue:p.adj
significance:p.adj.signif star:p.adj.signif modified_KH_p:p_KH_modified modified_KH_q:p.adj_KH_modified
HC3_stderr:SE_HC3 HC3_pvalue:p_HC3 HC3_qvalue:p.adj_HC3 HC3_estimate:effect_HC3 HC3_ci_low:ci_lo_HC3 HC3_ci_high:ci_hi_HC3
HC3_tau2:tau2_HC3 HC3_I2:I2_pct_HC3 HC3_Q_pvalue:Q_p_HC3 k:n_studies genus:taxon contrast:comparison sensitivity:exclusion
exact_name:species identity_key:taxon_id oral_reference_exact:oral_reference n_cohorts:n_cohorts estimate_role:estimate_type
oral_detections:n_oral_detected oral_gt_01pct:n_oral_above_0.1pct F5:Fig5F F6:Fig6B F7:Fig7CD F8:Fig8_model
detected_gt0:n_detected detected_gt01pct:n_above_0.1pct list:species_set mean_RA_pct:mean_RA_pct prevalence_gt01pct:prevalence_above_0.1pct
omitted:study_omitted panel:species_set n_projects_with_signal:n_positive_studies case_positive:n_case_positive control_positive:n_control_positive
combined_abundance_q:p.adj_abundance_8 combined_share_q:p.adj_share_8 contributors:n_contributors
modeled_genera:n_genera_tested differentially_abundant_genera:n_genera_significant significant:significant method:method spearman:spearman_rho
AUC:AUROC delta_AUC:delta_AUROC HC3_p:p_HC3 n_HC:n_control""")
def per(keys,**kwargs):
    for k in keys.split(): names.setdefault(k,{}).update(kwargs)
def many(keys,fields):
    per(keys,**pairs(fields))
names={}
many('02 21','n:n_records')
many('01 21','role:analysis_set')
many('03 04 16 18c 28b 28c 28e 28f 15a 15b 34a 34b','n:n_profiles N:n_profiles')
many('03','depth:read_depth')
many('04','mean:mean_dist median:median_dist')
many('11a 29','estimate:hedges_g')
many('10 09 09b 11b','n1:n_studies_S1 n2:n_studies_S2 n3:n_studies_S3 status:test_status')
many('16','mean:resampled_mean low:lower_bound high:upper_bound orig:full_mean available:n_available country_mean:country_weighted_mean n_per_stage:n_per_draw')
many('17','shannon_size:n_shannon simpson_size:n_simpson observed_genera_rarefied_5000_size:n_richness_5000 observed_genera_rarefied_5000_median:richness_median_5000 observed_genera_rarefied_5000_mean:richness_mean_5000')
many('18c','variable:term r2:R2 pseudo_f:pseudo_F factor_label:factor test_scope:analysis')
many('28','records:n_IBD median_PC1:median_PCoA1 median_PC2:median_PCoA2 mean_distance:mean_dist median_distance:median_dist Q1:dist_q25 Q3:dist_q75')
many('28b 28c','median_Shannon:shannon_median median_Simpson:simpson_median median_richness_at_5000:richness_median_5000 median_genera:richness_median')
many('28d','axis:source_axis display_axis:plotted_axis')
many('05','modeled_taxa:n_taxa_tested significant_taxa:n_significant direction_concordant_taxa:n_same_direction significant_and_direction_concordant_taxa:n_significant_same_direction sig_dir_percent:significant_same_direction_pct direction_only_percent:same_direction_pct')
many('14a 14b','version:sample_set')
many('14b','n:n_shared_genera sig:n_significant sign_agree:direction_agreement rho:spearman_rho')
many('15b 34b','tested:n_tested retained:n_retained')
many('15b','n_main_sig:n_significant_full n_sig:n_significant_subset')
many('19b','n_methods_tested:n_tested n_methods_significant:n_significant n_methods_direction:n_same_direction n_methods_sig_dir:n_significant_same_direction four_method_consensus:consensus_all_four')
many('06','n_records:n_oral_profiles represented:name_available identity_scope:matching_rule unit:abundance_unit')
many('06b 25','n:n_species represented:n_names_available detected:n_detected above_01pct:n_above_0.1pct')
many('07a','median_difference_CD_minus_Control:median_diff_CD_control')
many('07b','n:n_pairs observed_mean:observed_mean_pct shuffled_mean:reassigned_mean_pct null_q025:null_q025_pct null_q975:null_q975_pct permutations:n_permutations')
many('08 08l 22 30 12 31a 31c 31j 31n 31r','projects:study_ids')
many('08b','comparison_group:diagnosis oes_pct:median_OES_pct')
many('08c 08d 08e','cohort:study_id threshold:oral_prevalence_cutoff_pct n_source_species:n_reference_species positive:n_positive pct_positive:positive_pct auc:AUROC cohort_short:study_name')
many('08f 08g','beta:effect_size row_label:study_name subtype:case version:profiler pooled:pooled significant:significance')
many('08h','beta_sd:effect_size_SD contrast_key:comparison model:model_formula status:fit_status')
many('08i','group_key:stage_group mean_ra_pct:mean_RA_pct log10_mean_ra:log10_mean_RA_pct')
many('08j','overall_mean_ra_pct:cohort_mean_RA_pct')
many('08k','panel_F:Fig5F overall_mean_ra_pct:mean_fecal_RA_pct n_cohorts:n_cohorts_with_name')
many('08l','scope:reference_set q_two_posthoc:p.adj_post_hoc q_primary_three_diagnoses:p.adj_primary n_reference:n_reference_species positive_stools:n_positive_stools total_stools:n_stools')
many('08m','set_name:reference_set')
many('09b','removed:study_omitted')
many('23 24','study:study_name kind:feature_type positive:n_positive')
many('23','method:visit_summary median_ibd:median_IBD rank_biserial:rank_biserial_r')
many('25b','detected_gt0:new_detection detected_gt01pct:new_above_0.1pct')
many('26','scope:pairing n:n_pairs own_mean:within_mean own_median:within_median nonzero:n_nonzero other_mean:reassigned_mean delta:mean_diff')
many('27','scope:sample_set n:n_profiles detected:n_detected combined:n_combined added:new_species')
many('10','q_replicated:p.adj_replicated')
many('22 30','mean_Control_pct:mean_control_pct stage_test_q:stage_p.adj stage_modified_q:stage_p.adj_modified')
many('12 31a 31c 31j 31n 31r','mean_case:mean_case_fraction mean_control:mean_control_fraction estimate:diff_pp ci_low:ci_lo_pp ci_high:ci_hi_pp bootstrap_valid:n_valid_bootstraps')
many('31a 31o','gate:eligibility omit_country:country_omitted')
many('31c','p100:p_100k q100:p.adj_100k seed100:seed_100k')
many('31d','taxa:n_species pairs:n_pairs pathways:n_pathways participants:n_participants testable:n_testable significant:n_significant')
many('31e','full_name:pathway_name short_name:display_name pooled_pct:pooled_contribution_pct total324_N:n_total_324 total324_estimate:diff_total_324_pp total324_qvalue:p.adj_total_324 total282_N:n_total_282 total282_estimate:diff_total_282_pp total282_qvalue:p.adj_total_282 combined_abundance_N:n_contribution combined_abundance_estimate:diff_contribution_pp combined_abundance_qvalue:p.adj_contribution combined_abundance_q100:p.adj_contribution_100k combined_share_N:n_share combined_share_estimate:diff_share_pp combined_share_qvalue:p.adj_share combined_share_q100:p.adj_share_100k')
many('31f','nonzero:n_nonzero')
many('31g 31h','met_func_plot:met_func mean_abund:mean_fraction disease_subtype:diagnosis')
many('31i','diff:diff_fraction case_lab:comparison label:pathway_name pathway_label_full:pathway_label pathway_label:display_label')
many('31k','mean:pooled_mean_pct region:row_species taxon:pathway_name state:annotation_status')
many('31l','China:n_pathways_CN Spain:n_pathways_ES USA:n_pathways_US shared:n_shared_pathways n_studies_positive:n_positive_studies case_pos:n_case_positive control_pos:n_control_positive two_plus:n_annotated_in_2plus nonzero_all_three:n_positive_in_3 nonzero_two_plus:n_positive_in_2plus detected_shared:n_shared_positive F7_v10_9:prior_Fig7_flag')
many('31m','projects_positive:n_positive_studies IBD_positive:n_IBD_positive abundance_N:n_abundance abundance_n_nonzero:n_abundance_nonzero abundance_gate:abundance_eligibility abundance_q:p.adj_abundance_Fn combined8_abundance_q:p.adj_abundance_8 share_N:n_share share_n_nonzero:n_share_nonzero share_gate:share_eligibility share_q:p.adj_share_Fn combined8_share_q:p.adj_share_8')
many('31q','in_F6_estimate:included_in_Fig6 stool_species_positive:n_species_detected attributed_pathway_positive:n_pathway_positive both_positive:n_both functional_only:n_pathway_only species_only:n_species_only neither:n_neither F6_q:Fig6_p.adj')
many('13a','block:cohort_id')
many('13b','CI_role:interval_type')
many('32a','project:held_out_study case_n:n_IBD')
many('32b 32e','low:ci_lo high:ci_hi')
many('32c','species:feature role:evaluation selected_fits:n_selected available_fits:n_fits coefficient_per_training_SD:coefficient_per_SD')
many('32d','bootstrap_oneclass_redraws:n_bootstrap_redraws')
many('32e','project_id:validation delta:delta_AUROC')
many('32f','heldout:held_out_study train:n_train test:n_test features:n_features oral_features:n_oral_features')
many('34a 34b 34c','analysis:subset')
many('34a','full_b:effect_full full_q:p.adj_full')
many('34b','features:n_genera sig:n_significant full_sig:n_significant_full same:n_same_direction')
many('34c','V_regions:amplicon_regions country_names:country_list')
many('35a','stage1:stage_country1 stage2:stage_country2')
many('35b','pairs:n_country_pairs nonzero:n_pairs_with_differences')
many('35c','iso2:iso_a2 mean_relative_abundance:mean_fraction CN_minus_US_beta:effect_CN_minus_US CN_minus_US_q:p.adj_CN_minus_US')
# Remove only fields whose values are recovered exactly from a retained column or a documented missing-value mask.
duplicates={'cohort':'project','study_name':'project','estimate':'beta','stderr':'se','pvalue':'p_raw','qvalue':'fdr','N':'n','Control':'n_control','case_n':'n_case','comparison':'subtype'}
keys={}
def cols(t,seq):
    for k in t.split():keys[k]=seq.split()
cols('01','role stage modality countries projects records specimen_keys study_person_keys unmapped_records Control_including_reference IBD_including_subtypes CD UC IBD_unspecified')
cols('11a 29','site metric stage country project cases controls estimate stderr ci_low ci_high')
cols('16','site metric stage available n_per_stage orig mean low high country_mean')
cols('18a 18b','site stage metric group1 group2 n1 n2 statistic p p_fdr')
cols('18c','site factor_label n levels df r2 pseudo_f p_value fdr significance')
cols('28d','site scope display_axis group1 group2 n1 n2 median1 median2 statistic p p_fdr significance')
cols('14a 19a','site genus contrast method version estimate SE statistic p_value fdr significant')
cols('20b','site genus country1 country2 contrast estimate SE statistic p_value fdr significant')
cols('08 08l','scope stage comparison k N case_n Control n_control estimate stderr ci_low ci_high pvalue qvalue')
cols('08d','stage cohort_short cohort subtype n_case n_control auc p_raw fdr star')
cols('08f 08g','stage row_label project subtype n n_case n_control beta se ci_low ci_high p_raw fdr I2 pooled')
cols('08h','species stage subtype n_cohorts n n_case n_control beta_sd se p_raw fdr status')
cols('10 22 30','exact_name identity_key oral_reference_exact scope stage k N case_n Control countries mean_IBD_pct mean_Control_pct mean_all_pct estimate stderr ci_low ci_high pvalue qvalue HC3_estimate HC3_stderr HC3_ci_low HC3_ci_high HC3_pvalue HC3_qvalue')
cols('12 31a 31c 31j 31n 31r','pathway metric panel scope stage omitted k N case_n Control mean_case mean_control estimate ci_low ci_high pvalue qvalue p100 q100')
cols('31a','pathway metric omitted omit_country gate N case_n Control k mean_case mean_control estimate ci_low ci_high pvalue qvalue')
cols('31i','pathway label case mean_case mean_control diff fdr met_func')
cols('31o','pathway panel metric omitted gate N n_IBD n_HC n_nonzero prevalence k n_projects_with_signal')
cols('31m','pathway description projects_positive IBD_positive control_positive abundance_gate share_gate abundance_N abundance_n_nonzero abundance_q share_N share_n_nonzero share_q')
cols('08f 08g','stage row_label country project subtype n n_case n_control beta se ci_low ci_high p_raw fdr I2 pooled')
cols('31k','pathway taxon species state contributors mean case_mean_pp control_mean_pp difference_pp')
cols('31l','species F5 F6 F7 F8 China Spain USA shared detected_shared n_studies_positive case_pos control_pos')
cols('31q','species stage project n stool_species_positive attributed_pathway_positive both_positive functional_only species_only neither')
cols('34a','site analysis genus contrast N estimate SE statistic p_value q full_b full_q same_sign retained')
cols('35a','site country1 country2 stage1 stage2 stage_pair comparison modeled_genera differentially_abundant_genera')
