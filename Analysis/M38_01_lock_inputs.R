options(stringsAsFactors=FALSE, digits=17)
A <- normalizePath("..",winslash="/")
B <- dirname(A)
.libPaths(c(file.path(B,"tools/R_library"),file.path(B,"tools/R_library_r441"),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(digest)})
setDTthreads(2)
for (d in c("source_data","statistics","references","figures","qa")) dir.create(d,showWarnings=FALSE)
write_tsv <- function(x,p) fwrite(x,p,sep="\t",na="NA")
P <- file.path(A,"data_processing_closeout_2026-12-05")
W <- file.path(A,"shotgun_final_intake_2026-12-05")
F <- file.path(A,"figures1_8_extension_v2_2026-10-16")
N <- file.path(A,"figure6_integrated_NLD_v1_2026-10-16")
source_path <- function(x) file.path(A,x)
flags <- fread(file.path(P,"manuscript_age_flags_crosscheck.tsv"))
hold <- flags[formal_species_eligibility==TRUE,ids]
# Check cardinality without publishing the two participant keys.
stopifnot(length(hold)==2L, !anyDuplicated(hold), !anyNA(hold))
m <- fread(source_path("cohort_finalization_v3_2026-10-15/source_data/formal_species_case_control_person_manifest_v3.tsv"))
stopifnot(nrow(m)==1149L,!anyDuplicated(m$person_key),all(hold %in% m$person_key))
m[,final_role:=ifelse(person_key %chin% hold,"held_age_conflict","verified_adult_core")]
write_tsv(m[,.(person_key,source,project,stage,country,sample_id,subject_id,accession,primary_group_v3,subtype_v3,age,
               age_category,age_evidence,sex,final_role,control_definition_v3,analysis_species_version_v3,analysis_species_key_v3,
               actual_overall_function,actual_species_stratified_function)],
          "source_data/locked_adult_clinical_roster.tsv")
n <- m[final_role=="verified_adult_core"]
stopifnot(nrow(n)==1147,sum(n$primary_group_v3=="IBD")==807)
write_tsv(n[,.(N=.N,control=sum(primary_group_v3=="HC"),CD=sum(subtype_v3=="CD"),UC=sum(subtype_v3=="UC"),
                untyped=sum(subtype_v3=="IBD_unspecified"),function_overall=sum(actual_overall_function),
                function_stratified=sum(actual_species_stratified_function)),by=.(stage,country,project)],
          "source_data/locked_adult_cohort_counts.tsv")
q <- fread(file.path(W,"gut_pending1980_person_overlap.tsv"))
stopifnot(nrow(q)==1980, sum(nzchar(q$matched_existing_strict_person_keys))==1355)
write_tsv(q[,.(record_id,project,stage,country,phenotype,source_profiles,matched_existing_strict_person_keys,
                archived_run_flags,next_analysis_role,added_to_adult_core=FALSE)],"source_data/gut_pending_intake_disposition.tsv")
scores <- fread(file.path(F,"f15/source_data/Figure5_final_scores.tsv.gz"))
mem <- fread(file.path(F,"f15/source_data/Figure5_final_model_members.tsv"))
mem <- mem[!person_key %chin% hold]
write_tsv(mem,"source_data/figure5_model_members.tsv")
fn <- readRDS(source_path("cohort_expansion_UC_audit_v1_2026-10-15/analysis_ready/expanded_function_support_fits.rds"))
fm <- unique(fn$long[,.(person_key,project,stage,country,disease,disease_subtype,control_definition)])
fm <- fm[!person_key %chin% hold]
fm[,role:=ifelse(project=="NLD_Vila_LifeLines_comparison","population_support","verified_adult_core")]
sm <- fread(file.path(N,"source_data/expanded1774_candidate_function_manifest.tsv"))[!person_key %chin% hold]
im <- fread(file.path(W,"Ijaz25_function_manifest.tsv"))
im[,person_key:=paste0("IjazUZ_2017::",subject_id)]
im[,project:="PRJEB18780"]
im[,stage:="Stage 3"]
im[,country:="GBR"]
im[,disease:=ifelse(y==1,"IBD","HC")]
im[,disease_subtype:=ifelse(y==1,"CD","HC")]
im[,control_definition:=source_group]
stopifnot(nrow(im)==25,sum(im$y)==12,!any(im$person_key %chin% fm$person_key),!any(im$person_key %chin% m$person_key))
fm[, candidate_stratified := person_key %chin% sm$person_key]
write_tsv(rbindlist(list(fm,im[,.(person_key,project,stage,country,disease,disease_subtype,control_definition,
                                  role,candidate_stratified=TRUE)]),use.names=TRUE),
          "source_data/figure7_function_members.tsv")
saveRDS(list(excluded=hold,m=m,core=n,oes=scores[!person_key %chin% hold],ose_members=mem,
             function_overall=fn$long[!person_key %chin% hold],ped=im),
        "source_data/locked_analysis_inputs.rds")
cat("Adult roster locked: 1147; two age conflicts isolated; 25 Ijaz separate. No raw profiles or new model predictions assumed.\n")
