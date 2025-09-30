# Chom2025_depths.R shows F1 HiFi and parental short read depths
# across 2025 phased diploid Cochliomyia hominivorax assembly
library(cowplot)

setwd("C:/Users/david.luecke/Code/R-Fly_Comparative_Genomics/Chom2025_depth/")

source("ScaffoldDepth-FUNCTIONS.R")


# Import HiFi windows depth
df.Chom_depth_windows = make_df.DepthWindows(
  "Chom_diploid_phased.Chom_HiFi.align.depth_by_windows100kb.tsv", 
  "Chom_diploid_phased.fa.windows100kb_nmasked.csv"
  )

# Import parental scaffold depths
dfSexBias.Chom_diploid = make_df.depth.sexbias_NoReps(
  "Chom_diploid_phased.fa.nmasked.csv",
  "Chom_diploid_phased.SRR33955209-maternal.depth_by_scaffold.tsv",
  "Chom_diploid_phased.SRR33955208-paternal.depth_by_scaffold.tsv"
)

# Import parental window depths
l.dfDepthWindows.Chom_diploid = lapply(
  list(maternal = "Chom_diploid_phased.SRR33955209-maternal.depth_by_windows100kb.tsv",
       paternal = "Chom_diploid_phased.SRR33955208-paternal.depth_by_windows100kb.tsv"), 
  function(x){
    make_df.DepthWindows(x, "Chom_diploid_phased.fa.windows100kb_nmasked.csv")
  }
)



# HiFi depth by chromosome windows

# scaffold sizes, ordered by chromosome name without mat/pat label
df.Chom_seq_npos = df.Chom_depth_windows %>% 
  group_by(scaffold) %>% 
  summarise(n_windows = n()) %>%
  mutate(chr = sapply(str_split(scaffold, "-"), `[`, 2)) %>% 
  arrange(tolower(chr)) 

# genome-wide average HiFi depth ("unmasked" is all non-N bases)
AVG_HIFI_DEPTH = weighted.mean(df.Chom_depth_windows$depth_w0s, df.Chom_depth_windows$unmasked)

# chromosome-specific average HiFi depths
df.Chom_depth_chrs = df.Chom_depth_windows %>% 
  filter(str_detect(scaffold, "chromosome")) %>% 
  group_by(scaffold) %>% 
  summarise(total = sum(unmasked),
            avg = weighted.mean(depth_w0s, unmasked),
            norm = avg / AVG_HIFI_DEPTH)

# F1 depths per chromosome
df.Chom_F1_depths = df.Chom_depth_chrs %>%
  mutate(chromosome = str_split_i(scaffold, "-", 2)) %>% 
  group_by(chromosome) %>%
  summarize(F1 = sum(norm), 
            length = mean(total)) %>%
  arrange(desc(length)) %>%
  select(chromosome, F1)

# Summary of parent-specific depths per chromosome
df.Chom_parental_depths = dfSexBias.Chom_diploid %>% 
  mutate(scaffold = row.names(dfSexBias.Chom_diploid), 
         chromosome = str_split_i(scaffold, "-", 2)) %>% 
  group_by(chromosome) %>% 
  summarize(maternal = sum(depthF_n), 
            paternal = sum(depthM_n), 
            length = mean(length)) %>% 
  filter(str_detect(chromosome, "chrom")) %>%
  arrange(desc(length)) %>% 
  select(chromosome, maternal, paternal)

# normalized depths by chromosome, all reads
df.Chom_chrs_depths = left_join(df.Chom_F1_depths, df.Chom_parental_depths)
ratio.X_autosome = sapply(df.Chom_chrs_depths[,c(2,3,4)], function(x) x[6]/mean(x[1:5]) )
ratio.Y_autosome = sapply(df.Chom_chrs_depths[,c(2,3,4)], function(x) x[7]/mean(x[1:5]) )

# labels for plot facets to report depths per chromosome
LABELS.Chom_HiFi = data.frame(chr = str_replace(df.Chom_depth_chrs$scaffold, "chromosome", "chr_"), 
                      open = ' (', 
                      avg = format(round(df.Chom_depth_chrs$avg, 1), nsmall=1), 
                      close = 'X)') %>% 
                  unite("label", sep = "") %>%
                  mutate(scaffold = df.Chom_depth_chrs$scaffold) %>%
                  select(scaffold, label) %>%
                  deframe()

# shared plot parameters
AXIS_TEXT_SIZE=14
MALE_COLOR = "navy"
FEMALE_COLOR = "tomato2"

# plot with HiFi read depths
p.Chom_HiFi = ggplot(
    data = df.Chom_depth_windows %>% 
      filter(str_detect(scaffold, "chromosome")), 
    aes(x=position/10, y=depth_w0s)) + 
  geom_point() + 
  geom_hline(yintercept = AVG_HIFI_DEPTH, color = "red", linetype = 2, linewidth = 1) + 
  labs(y = "HiFi read depth (F1 male)",
       x = "Position (Mb)") +
  scale_y_continuous(breaks = seq(0,200,by=100)) +
  facet_wrap(~ scaffold, ncol=2, dir = "v",
             labeller = as_labeller(LABELS.Chom_HiFi)) +
  theme_bw() +
  theme(axis.text = element_text(size = AXIS_TEXT_SIZE),
        axis.title = element_text(size = AXIS_TEXT_SIZE + 2),
        strip.text = element_text(size = AXIS_TEXT_SIZE))


# Parental read depths by chromosome

# plot across windows, legend for next plot will cover both
p.Chom_parental_windows = ggplot(
    data = bind_rows(l.dfDepthWindows.Chom_diploid, .id = "parent") %>% 
      filter(str_detect(scaffold, "chromosome")) %>%
      mutate(chr = str_replace(scaffold, "chromosome", "chr_")) %>%
      mutate(alpha_value = ifelse(scaffold %in% df.Chom_seq_npos$scaffold[1:10], 
                            0, 1)), 
    aes(x = position/10, y = depth_norm, 
        colour = parent, alpha = alpha_value)) + 
  geom_point() + 
  scale_alpha(range = c(0.3, 0.8)) +
  scale_y_continuous(breaks = seq(0,2,by=2)) +
  scale_color_manual(values = c(FEMALE_COLOR, MALE_COLOR)) +
  geom_hline(yintercept = 1, color = "black", linetype = 2, linewidth = 1) + 
  coord_cartesian(ylim = c(0,3)) + 
  facet_wrap(~chr, ncol = 2, dir = "v", scales = "free_x") +
  labs(y = "Normalized read depth",
       x = "Position (Mb)") +
  theme_bw() +
  theme(axis.text = element_text(size = AXIS_TEXT_SIZE),
        axis.title = element_text(size = AXIS_TEXT_SIZE + 2),
        strip.text = element_text(size = AXIS_TEXT_SIZE),
        legend.position = "none")


# plot of average for each chromosome
p.Chom_parental_averages = ggplot(
  data = df.Chom_parental_depths %>% 
    pivot_longer(cols = c(maternal, paternal), 
                 names_to = "parent", 
                 values_to = "norm_depth") %>%
    mutate(Chr = str_replace(chromosome, "chromosome", "Chromosome ")),
  aes(x = Chr, y = norm_depth, fill = parent)) + 
  geom_col(position = "dodge2") +
  coord_cartesian(ylim = c(0,2.2)) +
  scale_fill_manual(values = c(FEMALE_COLOR, MALE_COLOR)) +
  labs(y = "Combined normalized read depth",
       x = "") +
  theme_bw() +
  theme(axis.title = element_text(size = AXIS_TEXT_SIZE + 2),
        strip.text = element_text(size = AXIS_TEXT_SIZE),
        axis.text.y = element_text(size = AXIS_TEXT_SIZE),
        axis.text.x = element_text(angle=90, size = AXIS_TEXT_SIZE + 1, vjust = 0.5),
        legend.title = element_text(size = AXIS_TEXT_SIZE + 1),
        legend.text = element_text(size = AXIS_TEXT_SIZE))


bottom_row = plot_grid(p.Chom_parental_windows, 
                       p.Chom_parental_averages, 
                       labels = c('B', 'C'), 
                       label_size = AXIS_TEXT_SIZE + 4,
                       rel_widths = c(2,1.1))
full_figure = plot_grid(p.Chom_HiFi, bottom_row, ncol = 1, 
                        labels = c('A',''), label_size = AXIS_TEXT_SIZE + 4)

pdf("Chom_depths-full_figure.pdf", width = 14, height = 14)
full_figure
dev.off()

