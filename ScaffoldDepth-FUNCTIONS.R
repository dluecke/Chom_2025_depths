# ScaffoldDepth-FUNCTIONS.R 
# Functions to read and process depth tsv files for scaffolds and windows

library(tidyverse)

# make_df.depth.sexbias_NoReps() a function to build the df.sexbias dataframe
# reports scaffold-specific bias in depths from sex-specific read mapping
# from single replicate female/male mapping depth means per scaffold reported site
# finds true means accounting for N sites and unreported 0s, and normalizes
# takes 3 files: 
#   N_COUNT_CSV: nmasked.csv headerless file with per-scaffold lengths N site counts
#     columns (no header in file): scaffoldID,length,N_count
#   DEPTH_F_TSV: depth_per_scaffold.tsv female per scaffold site count and mean depth
#   DEPTH_M_TSV: depth_per_scaffold.tsv male per scaffold site count and mean depth
#     columns (no header in file): scaffold  n_sites depth
#     (site count ie number observations to account for different 
#       samtools depth options for reporting depth=0 sites)
# reads in all files, sorts by scaffold length, calculates for each scaffold:
#   - total length, masked bp, unmasked length
#   - female and male normalized depths (to library genome average depth)
#   - F/M ratio of normalized depth
make_df.depth.sexbias_NoReps <- function(N_COUNT_CSV, DEPTH_F_TSV, DEPTH_M_TSV,
                                         AVG_CLIP_PCTILE = 0.05){
  # get scaffolds and lengths from asm fasta index
  NMASKED <- read.csv(N_COUNT_CSV, header = F,
                      col.names = c('scaffold', 'length', 'masked'))
  NMASKED$unmasked <- NMASKED$length - NMASKED$masked
  NMASKED <- NMASKED[order(-NMASKED$unmasked),]
  # input dataframes
  IN_DEPTHF <- read.table(DEPTH_F_TSV, header = F, row.names = 1, 
                          col.names = c('scaffold', 'n_sites', 'depth'))
  IN_DEPTHM <- read.table(DEPTH_M_TSV, header = F, row.names = 1, 
                          col.names = c('scaffold', 'n_sites', 'depth'))
  # scaffolds ordered by length
  SCAFFOLDS <- NMASKED$scaffold
  # start output df ordered by scaffold length
  SEXBIAS <- data.frame(length = NMASKED$length,
                        masked = NMASKED$masked,
                        unmasked = NMASKED$unmasked,
                        nsitesF = IN_DEPTHF[SCAFFOLDS,]$n_sites,
                        mean_depth.female = IN_DEPTHF[SCAFFOLDS,]$depth,
                        mean_depth.male = IN_DEPTHM[SCAFFOLDS,]$depth,
                        row.names = SCAFFOLDS)
  # treat missing values (no reported depth for scaffold) as 0
  SEXBIAS[is.na(SEXBIAS)] = 0
  # average genome-wide depths for each sex, weighted by non-N lengths
  # subset of scaffolds for average, can clip outliers by setting AVG_CLIP_PCTILE > 0
  SEXBIAS.clipped <- SEXBIAS %>% 
    filter(mean_depth.female > quantile(.$mean_depth.female, AVG_CLIP_PCTILE),
           mean_depth.female < quantile(.$mean_depth.female, (1-AVG_CLIP_PCTILE)),
           mean_depth.male > quantile(.$mean_depth.male, AVG_CLIP_PCTILE),
           mean_depth.male < quantile(.$mean_depth.male, (1-AVG_CLIP_PCTILE)))
  AVG_depth.female =  weighted.mean(SEXBIAS.clipped$mean_depth.female, 
                                    SEXBIAS.clipped$unmasked)
  AVG_depth.male =  weighted.mean(SEXBIAS.clipped$mean_depth.male, 
                                  SEXBIAS.clipped$unmasked)
  # normalized depths
  SEXBIAS$depthF_n <- SEXBIAS$mean_depth.female / AVG_depth.female
  SEXBIAS$depthM_n <- SEXBIAS$mean_depth.male / AVG_depth.male
  # sex bias (female / male)
  SEXBIAS$Depth_bias <- SEXBIAS$depthF_n / SEXBIAS$depthM_n

  return(SEXBIAS)
  
}



# make_df.DepthWindows() a function to find normalized depths per genome window
# from mean depths per genome window across sites with reported depth
# accounting for unreported 0s and N sites
# takes 2 files:
#   INFILE_DEPTH_WINDOWS 

make_df.DepthWindows <- function(INFILE_DEPTH_WINDOWS, INFILE_NMASKED_WINDOWS,
                                 AVG_CLIP_PCTILE = 0.05){
  # read in csv with total and masked bases per window, calculate unmasked per window
  DF.NMASKED <- read.csv(INFILE_NMASKED_WINDOWS, header = F, row.names = 1, 
                         col.names = c('window', 'total', 'masked'))
  DF.NMASKED$unmasked <- DF.NMASKED$total - DF.NMASKED$masked
  
  # read in tsv with average depths per window and number sites used
  DF.DEPTH_IN <- read.csv(INFILE_DEPTH_WINDOWS, sep = '\t', header = F,
                          col.names = c('scaffold', 'position',
                                        'window', 'nsites', 'depth'))
  row.names(DF.DEPTH_IN) = DF.DEPTH_IN$window
  # build depth df, treating unobserved windows (present in DF.NMASK) as depth 0
  DF.DEPTH <- data.frame(
    scaffold = rownames(DF.NMASKED) %>% str_split_i(pattern = ":", 1),
    position = rownames(DF.NMASKED) %>% str_split_i(pattern = ":", 2) %>% as.integer(),
    window = row.names(DF.NMASKED),
    nsites = DF.DEPTH_IN[row.names(DF.NMASKED),]$nsites,
    depth = DF.DEPTH_IN[row.names(DF.NMASKED),]$depth,
    unmasked = DF.NMASKED$unmasked,
    row.names = row.names(DF.NMASKED)
  )
  # missing values to 0
  DF.DEPTH[is.na(DF.DEPTH)] = 0
  # account for false or missing 0s in depth average
  DF.DEPTH <- DF.DEPTH %>% filter(unmasked > 0) %>% 
    mutate(depth_w0s = depth * nsites/unmasked, depth)
  # length-weighted average depth
  # subset of windows for average, can clip outliers by setting AVG_CLIP_PCTILE > 0
  DF.DEPTH.clipped <- DF.DEPTH %>% 
    filter(depth_w0s > quantile(.$depth_w0s, AVG_CLIP_PCTILE),
           depth_w0s < quantile(.$depth_w0s, (1-AVG_CLIP_PCTILE)))
  DEPTH_AVG = weighted.mean(DF.DEPTH.clipped$depth_w0s, 
                            DF.DEPTH.clipped$unmasked)
  # normalize by length-weighed average
  DF.DEPTH <- DF.DEPTH %>% mutate(depth_norm = depth_w0s / DEPTH_AVG)
  
  return(DF.DEPTH)
}

