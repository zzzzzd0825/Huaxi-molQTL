# Shared inputs and I/O helpers for multi-trait colocalization

.libPaths(c('/path/to/conda/envs/plot/lib/R/library','/path/to/huaxi-molqtl/R_libs',.libPaths()))
suppressPackageStartupMessages({library(data.table);library(jsonlite)})
setDTthreads(1)
P <- '/path/to/huaxi-molqtl'
O <- file.path(P,'colocalization')
D <- file.path(O,'multimethod_lead1Mb')
F <- file.path(O,'full_nominal'); C <- file.path(P,'conditional_signals')
bc <- '/path/to/workspace/software/bcftools/bin/bcftools'
atomic_rds <- function(x,path) {
 dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
 saveRDS(x,paste0(path,'.tmp'),compress=FALSE)
 stopifnot(file.rename(paste0(path,'.tmp'),path))
}
atomic_json <- function(x,path) {
 dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
 write_json(x,paste0(path,'.tmp'),pretty=TRUE,auto_unbox=TRUE)
 stopifnot(file.rename(paste0(path,'.tmp'),path))
}
fm <- fread(file.path(D,'features.tsv'))
regions <- fread(file.path(D,'regions.tsv'))
manifest <- fread(file.path(O,'coloc/trait_manifest.tsv'))
read_feature <- function(fid) {
 z <- readRDS(file.path(D,'qtl',paste0(fid,'.rds')))
 stopifnot(identical(z$feature_id,fid));z
}
read_gwas <- function(rid) {
 z <- readRDS(file.path(D,'gwas',paste0(rid,'.rds')))
 stopifnot(identical(z$region_id,rid));z
}
