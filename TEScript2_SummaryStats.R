#TE Script 2 - Summary stats, QC checks, and rarefaction curve 
#set working directory 
setwd("/Volumes/USB20FD/PhD Projects. Meetings. Protocols/Developmental Calf.pooling/Individual Calf/Code for Pub/TE")

#load the packages and the data
source("TEScript1_LoadData.R", echo=TRUE)

# some QC checks
min(sample_sums(datacalf_noSNP)) # 314043 lowest AMR count matrix 
max(sample_sums(datacalf_noSNP)) # 1321298 highest - was 1.7 mil but we took #30 out
sort(sample_sums(datacalf_noSNP)) #Don't need to get rid of anything, no big jumps in numbers
median(sample_sums(datacalf_noSNP)) #587637.5
mean(sample_sums(datacalf_noSNP)) #665805.8

#Create an object that is NOT normalized, but at the group level, not the counts level, since we cannot trust the counts level 
data_noSNP_group <- tax_glom(datacalf_noSNP, taxrank = "Group") #486 taxa and 46 samples

#Write CSV to do % AMR hits
Calf_AMRHits<- sample_sums(data_noSNP_group)
write.csv(Calf_AMRHits, "output_data/IndivCalf_AMRHits.csv")

# TE Rarefaction Curve -------------------------------------------------------
#subset ASV table
amr_matrix <- otu_table(datacalf_noSNP)
amr_matrix <- as.matrix(amr_matrix)

#Rarefaction curve function - if this has been run already from the 16S work, disregard
calculate_rarefaction_curves <- function(otu_matrix, measures, depths) {
  require('plyr') # ldply
  require('reshape2') # melt
  
  estimate_rarified_richness <- function(otu_matrix, measures, depth) {
    if(max(sample_sums(otu_matrix)) < depth) return()
    otu_matrix <- prune_samples(sample_sums(otu_matrix) >= depth, otu_matrix)
    
    rarified_otu_matrix <- rarefy_even_depth(otu_matrix, depth, verbose = FALSE)
    
    alpha_diversity <- estimate_richness(rarified_otu_matrix, measures = measures)
    
    # as.matrix forces the use of melt.array, which includes the Sample names (rownames)
    molten_alpha_diversity <- melt(as.matrix(alpha_diversity), varnames = c('Sample', 'Measure'), value.name = 'Alpha_diversity')
    
    molten_alpha_diversity
  }
  
  names(depths) <- depths # this enables automatic addition of the Depth to the output by ldply
  rarefaction_curve_data <- ldply(depths, estimate_rarified_richness, otu_matrix = otu_matrix, measures = measures, .id = 'Depth', .progress = ifelse(interactive(), 'text', 'none'))
  
  # convert Depth from factor to numeric
  rarefaction_curve_data$Depth <- as.numeric(levels(rarefaction_curve_data$Depth))[rarefaction_curve_data$Depth]
  
  rarefaction_curve_data
}

#calculate observed and Shannon at different depths (caps at 1 mil) ####
amr_rarefaction_curve_data <- calculate_rarefaction_curves(amr_matrix, c('Observed'), rep(c(1, 10, 100, 1000, 1:100 * 10000), each = 10))
summary(amr_rarefaction_curve_data)

amr_rarefaction_curve_data_summary <- ddply(amr_rarefaction_curve_data, c('Depth', 'Sample', 'Measure'), summarise, Alpha_diversity_mean = mean(Alpha_diversity), Alpha_diversity_sd = sd(Alpha_diversity))

amr_rarefaction_curve_data_summary_verbose <- merge(amr_rarefaction_curve_data_summary,data.frame(sample_data(datacalf_noSNP)), by.x = 'Sample', by.y = 'row.names')
#The stupid sampleID's dont match so you will have to make them different 
#amrrarefaction_foals<-data.frame(sample_data(datafoal_noSNP))

#Okay back to your regularly scheduled programming
View(amr_rarefaction_curve_data_summary_verbose)

# Create the paired plot
#Create the cohort palette
cohort_palette <- c("Pre3"="#559e83","Pre1"="#5a5255","Pre2"="#1b85b8","Post1"="#ae5a41","Post2"="#c3cb71")

# This is the corrected and enhanced version of the plot
rarefactionte <- ggplot(
  data = amr_rarefaction_curve_data_summary_verbose,
  mapping = aes(
    x = Depth,
    y = Alpha_diversity_mean,
    ymin = Alpha_diversity_mean - Alpha_diversity_sd,
    ymax = Alpha_diversity_mean + Alpha_diversity_sd,
    colour = weaning,
    group = Sample
  )
) +
  geom_line(size = 1) +  # Make lines thicker
  scale_x_continuous(
    breaks = c(
      seq(0, 300000, by = 50000),
      seq(400000, 1000000, by = 100000)
    ),
    labels = comma
    #breaks = seq(0, max(amr_rarefaction_curve_data_summary_verbose$Depth), by = 100000),
    #labels = comma
  ) +
  facet_wrap(
    facets = ~ Measure,
    scales = 'free_y'
  ) +
  scale_colour_manual(values = cohort_palette) +
  theme_bw() +
  labs(
    y = "Observed Richness",
    x = "Total ARGs Classified per Sample",
    title = "Sequencing Depth by Age Cohort"
  ) +
  theme(
    legend.position = "none",
    plot.margin = unit(c(0.75, 0.75, 0.75, 0.75), "cm"),
    panel.border = element_rect(colour = "black", size = 1.7),
    axis.ticks = element_line(size = 1, colour = "black"),
    plot.title = element_text(size = 30),
    axis.title.y = element_text(size = 24, vjust = 1.5),
    axis.text.x = element_text(size = 24, colour = "black", angle=45, hjust=1),
    axis.text.y = element_text(size = 24, colour = "black"),
    axis.title.x = element_text(size = 24),
    panel.grid.major.x = element_blank(),
    panel.background = element_blank(),  # removes any remaining gray fill
    strip.background = element_blank(),   # removes gray bar
    strip.text = element_blank()
  )
rarefactionte
ggsave("output_data/rarefactioncurvete.png",rarefactionte)

# Plot rarefaction results for non-host reads 
## read the two tables ---------------
rarefaction_counts    <- read.table(
  "data/rarefaction_Raw_counts.txt",
  sep   = "\t",
  header = TRUE,
  stringsAsFactors = FALSE
)

rarefaction_metadata  <- read.table(
  "data/metadatafilenewTE.txt",
  sep   = "\t",
  header = TRUE,
  stringsAsFactors = FALSE
)

## inspect the key columns -----------
names(rarefaction_counts)
names(rarefaction_metadata)

## --- left-join metadata onto counts ---
merged_df <- rarefaction_counts %>% 
  left_join(rarefaction_metadata,
            by = c("Sample" = "SampleID"))

## check result -----------------------
head(merged_df)

# Filter out samples without weaning information
filtered_df <- merged_df %>% 
  filter( sample_type != "Fecal_pool" & sample_type != "DNA_pool" & !is.na(weaning) & Sample != "NAHMS2_IndivTE_30")

# Calculate read numbers
filtered_df <- filtered_df %>% 
  mutate(Rarefied_reads = SubsamplePercent * Nonhost)

filtered_df <- filtered_df %>% 
  mutate(Rarefied_reads = as.numeric(SubsamplePercent) / 100 * Nonhost)

# set order
filtered_df$weaning <- factor(filtered_df$weaning, levels = c("Pre1", "Pre2","Pre3","Post1","Post2"))

# add 0's
zero_rows <- filtered_df %>% 
  distinct(Sample, Level, .keep_all = TRUE) %>%  # keep one row per group
  mutate(
    SubsamplePercent = 0,     # optional – set to 0 if you keep this column
    Rarefied_reads   = 0,
    Count_unique     = 0
  )
filtered_df <- bind_rows(filtered_df, zero_rows) %>% 
  arrange(Sample, Level, Rarefied_reads)



# plot the figure at the group level
p <- ggplot(filtered_df %>%                         # start from your latest table
              filter(Level == "group"), # Removed the 0 counts
            aes(x = Rarefied_reads,
                y = Count_unique,
                group  = Sample,                        # one line per sample
                colour = weaning)) +                    # colour by weaning status
  geom_line(size = 1) +
  #geom_smooth(method = "loess",        # <─ smoother instead of raw line
  #            se     = FALSE,          #   hide grey confidence band
  #            span   = 0.5,            #   adjust for more / less smoothing
  #            size   = .6) +
  geom_point(size = 1.5) +
  scale_x_continuous(labels = label_comma()) +
  labs(x = "Rarefied nonhost reads",
       y = "Observed Richness",
       colour = "Weaning") +
  scale_colour_manual(values = cohort_palette) +          # pick any palette you like
  theme_bw()+
  theme(
    panel.grid.major = element_blank(),            # ↩ remove gridlines
    panel.grid.minor = element_blank()
  )

p


#
##
## Calculating Percent_of_total_richness  ####
##
#

filtered_df <- filtered_df %>% 
  group_by(Sample, Level) %>%                                 # do it per sample × level
  mutate(
    total_richness_observed = Count_unique[which.max(SubsamplePercent)],
    Percent_of_total_richness = Count_unique / total_richness_observed
  ) %>% 
  ungroup()


#
##
## Code with smooth lines intersecting at 0,0
##
#

## 1 ───────────────────────────────
##   split data > 0  and build the loess curves
smth_df <- filtered_df %>% 
  filter(Level == "group", Rarefied_reads > 0) %>%      # keep >0 for the fit
  group_by(Sample) %>% 
  arrange(Rarefied_reads) %>% 
  nest() %>%                                            # one row per sample
  mutate(                                              # fit loess per sample
    fit  = map(data, ~ loess(Percent_of_total_richness ~ Rarefied_reads,
                             data = .x, span = .5)),
    grid = map(data, ~ tibble(
      Rarefied_reads = seq(min(.x$Rarefied_reads),
                           max(.x$Rarefied_reads),
                           length.out = 200)))
  ) %>% 
  mutate(pred = map2(grid, fit,
                     ~ mutate(.x,
                              Percent_of_total_richness =
                                predict(.y, newdata = .x)))) %>% 
  select(Sample, pred) %>% 
  unnest(pred) %>%                                      # smoothed lines
  left_join(filtered_df %>% distinct(Sample, weaning, Count_unique),  # add weaning colours
            by = "Sample", relationship = "many-to-many" )

## 2 ───────────────────────────────
##   one straight segment  (0,0)  →  first smoothed point  per sample
link_df <- smth_df %>% 
  group_by(Sample) %>% 
  slice_min(order_by = Rarefied_reads, n = 1) %>%       # first point of curve
  mutate(x0 = 0, y0 = 0)                                # add origin

## 3 ───────────────────────────────
##   plot

### Zoomed in plot ####
p3 <- ggplot() +
  geom_segment(data = link_df,
               aes(x = x0, y = y0,
                   xend = Rarefied_reads,
                   yend = Percent_of_total_richness,
                   colour = weaning, group = Sample),
               linewidth = .3) +
  geom_line(data = smth_df,
            aes(x = Rarefied_reads,
                y = Percent_of_total_richness,
                colour = weaning, group = Sample),
            linewidth = .3) +
  coord_cartesian(xlim = c(0, 50e6)) +
  scale_y_continuous(breaks = seq(0, 1, .1)) +
  scale_x_continuous(
    breaks       = seq(0, 50e6, 5e6),   # major ticks every 5 000 000
    minor_breaks = seq(0, 50e6, 1e6)
  ) +
  labs(x = "Rarefied Nonhost Reads (0 – 50,000,000)",
       y = "Proportion of Total Observed Richness",
       colour = "Weaning") +
  scale_colour_manual(values = cohort_palette) +
  theme_bw() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks.length     = unit(4, "pt"),          # length of all ticks
        axis.ticks.length.x   = unit(4, "pt"),          # (override if wanted)
        axis.ticks.x          = element_line(),         # major ticks (default)
        axis.ticks.x.bottom   = element_line())         # make sure bottom axis drawn


p3

ggsave("Example_data/NAHMS_rarefaction_by_weaning_percent_richness_50M_clean_lines.png",           # file name (extension = PNG)
       plot   = p3,                        # plot object to save
       width  = 8,                        # inches  (adjust as needed)
       height = 6,                        # inches
       dpi    = 300)  

##

p4 <- ggplot() +
  geom_segment(data = link_df,
               aes(x = x0, y = y0,
                   xend = Rarefied_reads,
                   yend = Percent_of_total_richness,
                   colour = weaning, group = Sample),
               linewidth = .3) +
  geom_line(data = smth_df,
            aes(x = Rarefied_reads,
                y = Percent_of_total_richness,
                colour = weaning, group = Sample),
            linewidth = .3) +
  scale_y_continuous(breaks = seq(0, 1, .1)) +
  scale_x_continuous(
    breaks = scales::pretty_breaks(n = 10)
  ) +
  labs(x = "Rarefied Nonhost Reads",
       y = "Proportion of Total Observed Richness",
       colour = "Weaning") +
  scale_colour_manual(values = cohort_palette) +
  theme_bw() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks.length     = unit(4, "pt"),          # length of all ticks
        axis.ticks.length.x   = unit(4, "pt"),          # (override if wanted)
        axis.ticks.x          = element_line(),         # major ticks (default)
        axis.ticks.x.bottom   = element_line())         # make sure bottom axis drawn


p4

ggsave("output_data/NAHMS_rarefaction_percent_richness_clean_lines.png",           # file name (extension = PNG)
       plot   = p4,                        # plot object to save
       width  = 8,                        # inches  (adjust as needed)
       height = 6,                        # inches
       dpi    = 300)
