library("rtracklayer")
library("tidyverse")
library("Biostrings")
library("seqinr")
library("clipr")
library(RColorBrewer)

setwd("/home/borshon/Downloads/thesis")

# ref_cerio_gtf <- rtracklayer::import('1_ref_sequence_cerio/NC_068274_annotations.gtf') %>%
#   as.data.frame() %>%
#   filter(type == 'gene') %>%
#   select(gene,start,end,width,strand) %>%
#   arrange(start)
#
#
# write_csv(ref_cerio_gtf,'1_ref_sequence_cerio/annotated_ref_cerio.csv')
#

cerio_dl_mt_genome <- Biostrings::readDNAStringSet(
  "1_dl_lake_cerio/mt_cerio_dlake_ref_cornuta.fasta"
)
cerio_dl_mt_genome <- cerio_dl_mt_genome[[1]]

dl_cerio_gff <- rtracklayer::import(
  "1_dl_lake_cerio/mitos_cerio_dl/Galaxy31-[MITOS2 on dataset 28_ GFF].gff"
) %>%
  as.data.frame() %>%
  filter(type %in% c("gene", "rRNA", "tRNA")) %>%
  select(name = Name, type, start, end, width, strand) %>%
  filter(!(name %in% c("trnI_1(gat)"))) %>%
  arrange(start) %>%
  add_row(
    name = "control region",
    type = "spacer",
    start = 14729,
    end = 15051,
    width = 323,
    strand = "+"
  ) %>%
  mutate(
    next_gene = lead(name),
    next_start = lead(start),
    intergenic_nt = if_else(
      row_number() == n(),
      15051 - end + first(start) - 1,
      next_start - end - 1
    )
  ) %>%
  mutate(
    relation = case_when(
      is.na(intergenic_nt) ~ NA_character_,
      intergenic_nt > 0 ~ "intergenic spacer",
      intergenic_nt == 0 ~ "adjacent",
      intergenic_nt < 0 ~ "overlap"
    ),
    overlap_length = ifelse(intergenic_nt < 0, abs(intergenic_nt), 0)
  ) %>%
  rowwise() %>%
  mutate(
    sequence = if (strand == "+") {
      as.character(subseq(cerio_dl_mt_genome, start, end))
    } else {
      as.character(reverseComplement(subseq(cerio_dl_mt_genome, start, end)))
    }
  ) %>%
  ungroup() %>%
  relocate(strand, .after = last_col())


#### gene lengths bar chart

genes_length <- dl_cerio_gff %>%
  filter(type %in% c("gene", "rRNA"))

sum(nchar(genes_length$sequence))
mean(genes_length$width)
sd(genes_length$width)

plot_genes_length <- ggplot(genes_length) +
  geom_bar(
    mapping = aes(x = name, y = width, fill = type),
    stat = "identity"
  ) +
  geom_label(
    aes(x = name, y = width, label = width),
    fill = "white",
    fontface = "bold",
    size = 5,
    label.size = 0, # no border
    label.padding = unit(0.1, "lines"),
    vjust = -0.3
  ) +
  labs(
    y = "length (bp)",
    x = "protein coding genes (PCGs)"
  ) +
  scale_y_continuous(
    limits = c(0, 2000),
    expand = c(0, 0)
  ) +
  scale_fill_manual(
    values = c(
      gene = "#3cd5be",
      rRNA = "#ff3838"
    )
  ) +
  theme_linedraw() +
  theme(
    axis.text.x = element_text(
      margin = margin(t = 5, b = 5),
      size = 15,
      face = "bold"
    ),
    axis.title.x = element_text(
      size = 14,
      face = "bold"
    ),
    axis.title.y = element_text(
      size = 14,
      face = "bold"
    )
  )

ggsave("./0_svgs/plot_genes_length.svg",
  plot = plot_genes_length,
  width = 8 * 1.5,
  height = 5 * 1.5
)

### spacer region length

spacer_overlap <- dl_cerio_gff %>%
  mutate(
    region = paste(name, next_gene, sep = "-")
  ) %>%
  filter(
    relation %in% c("overlap")
  ) %>%
  mutate(intergenic_nt = abs(intergenic_nt))

spacer_color <- "#9c7606"

plot_overlaps <- ggplot(
  spacer_overlap,
  aes(
    x = intergenic_nt + 1,
    y = reorder(region, intergenic_nt)
  )
) +
  geom_segment(
    aes(
      x = 0,
      xend = intergenic_nt,
      yend = reorder(region, intergenic_nt)
    ),
    linewidth = 1.5,
    color = spacer_color
  ) +
  geom_point(
    size = 13,
    shape = 21,
    fill = "white",
    color = spacer_color,
    stroke = 1.2
  ) +
  geom_text(
    aes(label = abs(intergenic_nt)),
    hjust = 0.5,
    fontface = "bold",
    color = spacer_color
  ) +
  scale_x_continuous(
    limits = c(0, 65),
    breaks = seq(0, 60, 5),
    expand = c(0, 0)
  ) +
  labs(
    x = "overlap (bp)",
    y = "gene pairs"
  ) +
  theme_linedraw() +
  theme(
    axis.text.y = element_text(
      size = 12,
      face = "bold",
      colour = spacer_color
    ),
    axis.title.x = element_text(
      size = 12,
      face = "bold"
    ),
    axis.title.y = element_text(
      size = 12,
      face = "bold"
    )
  )

plot_overlaps

ggsave(
  "./0_svgs/plot_overlap.svg",
  plot = plot_overlaps,
  width = 6 * 1.5,
  height = 6 * 1.5
)



ing_spacer <- dl_cerio_gff %>%
  filter(
    intergenic_nt > 0
  )

sum(ing_spacer$intergenic_nt)

mean(ing_spacer$intergenic_nt)

sd(ing_spacer$intergenic_nt)

overlaps <- dl_cerio_gff %>%
  filter(
    relation == "overlap"
  )

sum(overlaps$overlap_length)
mean(overlaps$overlap_length)
sd(overlaps$overlap_length)


#### calculating A,T,G,C contents

mt_seqs <- DNAStringSet(dl_cerio_gff$sequence)
mt_freq <- alphabetFrequency(mt_seqs, baseOnly = TRUE)

dl_cerio_atgc <- cbind(
  dl_cerio_gff,
  mt_freq[, c("A", "T", "G", "C")]
) %>%
  mutate(
    total = `A` + `T` + `G` + `C`,
    AT = `A` + `T`,
    GC = `G` + `C`,
    AT_perc = AT / total,
    GC_perc = GC / total,
    AT_skew = (`A` - `T`) / (`A` + `T`),
    GC_skew = (`G` - `C`) / (`G` + `C`)
  )

window <- 200
stp <- 20


get_gc_frame <- function(dna_s) {
  starts <- seq(1, nchar(dna_s) - window + 1, by = stp)

  gc <- sapply(starts, function(i) {
    s <- subseq(dna_s, start = i, width = window)
    letterFrequency(s, c("G", "C"), as.prob = TRUE) |> sum() * 100
  })

  gc_df <- data.frame(
    position = starts,
    GC = gc
  )

  gc_df
}


## GC curve

mt_dna_gc <- get_gc_frame(cerio_dl_mt_genome)

pcg_dna <- dl_cerio_gff %>%
  filter(
    type == "gene"
  ) %>%
  select(
    sequence
  )

pcg_seq <- paste0(pcg_dna$sequence, collapse = "") %>% DNAString()

pcg_seq_gc <- get_gc_frame(pcg_seq)

trn_dna <- dl_cerio_gff %>%
  filter(
    type == "tRNA"
  ) %>%
  select(
    sequence
  )

trn_seq <- paste0(trn_dna$sequence, collapse = "") %>% DNAString()

trn_seq_gc <- get_gc_frame(trn_seq)

rrn_dna <- dl_cerio_gff %>%
  filter(
    type == "rRNA"
  ) %>%
  select(
    sequence
  )

rrn_seq <- paste0(rrn_dna$sequence, collapse = "") %>% DNAString()

rrn_seq_gc <- get_gc_frame(rrn_seq)


plot_mtgc <- ggplot() +
  geom_line(
    data = mt_dna_gc,
    mapping = aes(
      x = position,
      y = GC
    ),
    color = "#066f9c",
    linewidth = 0.5
  ) +
  theme_linedraw() +
  labs(
    x = "Genome position (bp)",
    y = "GC (%)"
  ) +
  scale_x_continuous(
    expand = c(0, 1),
    breaks = seq(0, 15000, 1000)
  ) +
  theme(
    axis.text.y = element_text(
      size = 14,
      face = "bold"
    ),
    axis.text.x = element_text(
      size = 12,
      face = "bold"
    ),
    axis.title.y = element_text(
      size = 14,
      face = "bold"
    ),
    axis.title.x = element_text(
      size = 14,
      face = "bold"
    )
  )

ggsave(
  "./0_svgs/plot_mtgc.svg",
  plot = plot_mtgc,
  width = 7 * 1.5,
  height = 5 * 1.5
)

## atgc nucleotide stats

mt_dna_freq <- alphabetFrequency(cerio_dl_mt_genome, baseOnly = TRUE)

(mt_dna_freq["A"] + mt_dna_freq["T"]) / sum(mt_dna_freq)
(mt_dna_freq["G"] + mt_dna_freq["C"]) / sum(mt_dna_freq)

(mt_dna_freq["A"] - mt_dna_freq["T"]) / (mt_dna_freq["A"] + mt_dna_freq["T"])
(mt_dna_freq["G"] - mt_dna_freq["C"]) / (mt_dna_freq["G"] + mt_dna_freq["C"])



pcg_seq_freq <- alphabetFrequency(pcg_seq, baseOnly = TRUE)

(pcg_seq_freq["A"] + pcg_seq_freq["T"]) / sum(pcg_seq_freq)
(pcg_seq_freq["G"] + pcg_seq_freq["C"]) / sum(pcg_seq_freq)

(pcg_seq_freq["A"] - pcg_seq_freq["T"]) / (pcg_seq_freq["A"] + pcg_seq_freq["T"])
(pcg_seq_freq["G"] - pcg_seq_freq["C"]) / (pcg_seq_freq["G"] + pcg_seq_freq["C"])



trn_seq_freq <- alphabetFrequency(trn_seq, baseOnly = T)

(trn_seq_freq["A"] + trn_seq_freq["T"]) / sum(trn_seq_freq)
(trn_seq_freq["G"] + trn_seq_freq["C"]) / sum(trn_seq_freq)

(trn_seq_freq["A"] - trn_seq_freq["T"]) / (trn_seq_freq["A"] + trn_seq_freq["T"])
(trn_seq_freq["G"] - trn_seq_freq["C"]) / (trn_seq_freq["G"] + trn_seq_freq["C"])

rrn_seq_freq <- alphabetFrequency(rrn_seq, baseOnly = T)

(rrn_seq_freq["A"] + rrn_seq_freq["T"]) / sum(rrn_seq_freq)
(rrn_seq_freq["G"] + rrn_seq_freq["C"]) / sum(rrn_seq_freq)

(rrn_seq_freq["A"] - rrn_seq_freq["T"]) / (rrn_seq_freq["A"] + rrn_seq_freq["T"])
(rrn_seq_freq["G"] - rrn_seq_freq["C"]) / (rrn_seq_freq["G"] + rrn_seq_freq["C"])


#### calculating codons & RSCU



dl_cerio_pcg <- dl_cerio_gff %>%
  filter(type == "gene") %>%
  select(sequence)

merged_pcg_seq <- paste(dl_cerio_pcg$sequence, collapse = "")

rscu <- uco(s2c(merged_pcg_seq), frame = 0, as.data.frame = T) %>%
  mutate(freq = 100 * freq)

rscu <- rscu %>%
  mutate(codon = toupper(codon)) %>%
  mutate(codon = gsub("T", "U", codon)) %>%
  mutate(codon = factor(codon, levels = codon)) %>%
  filter(!(AA == "Stp"))


plot_rscu <- ggplot(
  rscu,
  aes(codon, RSCU, fill = AA)
) +
  geom_col() +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    colour = "red",
    linewidth = 0.7
  ) +
  geom_label(
    aes(label = round(RSCU, 2)),
    fill = "white",
    colour = "black",
    label.size = 0, # no border
    label.padding = unit(0.1, "lines"),
    vjust = -0.3
  ) +
  facet_wrap(
    ~AA,
    scales = "free_x",
    nrow = 4
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      size = 10,
      face = "bold"
    ),
    strip.text = element_text(
      size = 14,
      face = "bold"
    ),
    axis.title.y = element_text(
      size = 14,
      face = "bold"
    ),
    axis.title.x = element_text(
      size = 14,
      face = "bold"
    ),
    panel.spacing = unit(0.4, "lines"),
    legend.position = "none"
  ) +
  expand_limits(y = max(rscu$RSCU) + 1)


ggsave(
  "./0_svgs/plot_rscu.svg",
  plot = plot_rscu,
  width = 7 * 1.5,
  height = 5 * 1.5
)


### csv file to drawing

dl_cerio_csv <- dl_cerio_gff %>%
  mutate(
    name = name,
    type = as.character(type),
    start,
    stop = end,
    strand
  ) %>%
  mutate(
    type = ifelse(
      type == "gene",
      "CDS",
      type
    )
  ) %>%
  select(
    name, type, start, stop, strand
  )

write_tsv(dl_cerio_csv, "1_dl_lake_cerio/dl_cerio_pook.tsv")

#### nucleotide compositions


#### comparative genomics

#### variable and conserved sites & k2p distance

library("ape")

aln_gene <- ape::read.dna("2_daphnid_gene_aligns/fa/atp6.fa", format = "fasta")

var_sites <- length(ape::seg.sites(aln_gene))

var_sites
ncol(aln_gene) - var_sites

gene_k2p <- ape::dist.dna(
  x = aln_gene,
  model = "K80",
  pairwise.deletion = F
) %>% as.vector()

mean(gene_k2p)
sd(gene_k2p)


## k2p and ka/ks and varcon plots

k2pka <- read_csv("./kpkaks.csv") %>%
  mutate(
    total = variable + conserved,
    var_perc = (variable / total) * 100,
    con_perc = (conserved / total) * 100,
    kaksratio = ka / ks
  )


plot_df <- k2pka %>%
  mutate(
    conserved = -con_perc, # left side
    variable  =  var_perc # right side
  ) %>%
  select(gene, conserved, variable) %>%
  pivot_longer(-gene,
    names_to = "type",
    values_to = "percent"
  )


plot_varcon <- ggplot(
  plot_df,
  aes(
    x = percent,
    y = factor(gene, levels = rev(k2pka$gene)),
    fill = type
  )
) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = paste0(round(abs(percent), 2), "%")),
    hjust = ifelse(plot_df$percent < 0, 1.05, -0.05),
    size = 5,
    fontface = "bold"
  ) +
  geom_vline(xintercept = 0) +
  scale_x_continuous(
    limits = c(-100, 100),
    breaks = seq(-100, 100, 20),
    labels = abs
  ) +
  scale_fill_manual(
    values = c(
      conserved = "#be45ff",
      variable = "#45ffcd"
    )
  ) +
  labs(
    x = "Percentages",
    y = "Gene"
  ) +
  theme_classic() +
  theme(
    axis.text.y = element_text(
      size = 13,
      face = "bold"
    ),
    axis.title.y = element_text(
      size = 14,
      face = "bold"
    ),
    axis.title.x = element_text(
      size = 14,
      face = "bold"
    )
  )

ggsave(
  "./0_svgs/plot_varcon.svg",
  plot = plot_varcon,
  width = 10 * 1.5,
  height = 5 * 1.5
)


plot_k2p <- ggplot(
  k2pka,
  aes(
    x = factor(gene, levels = gene),
    y = k2p_mean
  )
) +
  geom_col(fill = "#66C2A5", width = 0.9) +
  geom_errorbar(
    aes(
      ymin = k2p_mean - k2p_sd,
      ymax = k2p_mean + k2p_sd
    ),
    width = 0.25,
    linewidth = 0.5
  ) +
  geom_label(
    aes(x = gene, y = k2p_mean, label = sprintf("%.2f", k2p_mean)),
    fill = "white",
    colour = "black",
    fontface = "bold",
    size = 4,
    label.size = 0, # no border
    label.padding = unit(0, "lines"),
    vjust = -0.3
  ) +
  labs(
    x = "Different genes",
    y = "Mean K2P distance"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      face = "bold",
      size = 14
    ),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(
      size = 12,
      face = "bold"
    )
  )

plot_k2p

ggsave(
  "./0_svgs/plot_k2p.svg",
  plot = plot_k2p,
  width = 7 * 1.5,
  height = 5 * 1.5
)


library("ggrepel")

plot_kaks <- ggplot(k2pka, aes(x = ka, y = ks)) +

  ## Ka/Ks = 1
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "#4C72B0",
    linewidth = 0.8
  ) +

  ## Ka/Ks = 0.3
  geom_abline(
    slope = 1 / 0.3,
    intercept = 0,
    linetype = "dashed",
    colour = "#601c91",
    linewidth = 0.8
  ) +

  ## Ka/Ks = 2.5
  geom_abline(
    slope = 1 / 2.5,
    intercept = 0,
    linetype = "dashed",
    colour = "#DD8452",
    linewidth = 0.8
  ) +
  geom_label_repel(
    aes(label = gene, fill = gene),
    colour = "white",
    size = 5,
    fontface = "bold",
    label.size = 0,
    show.legend = FALSE
  ) +
  labs(
    x = "Ka rates",
    y = "Ks rates"
  ) +
  coord_cartesian(
    xlim = c(0, max(k2pka$ka) * 1.15),
    ylim = c(0, max(k2pka$ks) * 1.10)
  ) +
  theme_linedraw() +
  theme(
    axis.text = element_text(
      size = 13,
      face = "bold"
    ),
    axis.title = element_text(
      size = 14,
      face = "bold"
    )
  )

plot_kaks

ggsave(
  "./0_svgs/plot_kaks.svg",
  plot = plot_kaks,
  width = 6 * 1.5,
  height = 6 * 1.5
)

### sequence depth linechart

seq_depth <- read_tsv(
  "depth.txt",
  col_names = c("ref", "pos", "depth")
) %>%
  mutate(window = ((pos - 1) %/% 100) * 100 + 1) %>%
  group_by(window) %>%
  summarise(
    mean_depth = mean(depth),
    .groups = "drop"
  )


plot_depth <- ggplot(
  seq_depth,
  aes(window, mean_depth)
) +
  geom_line(
    linewidth = 0.8,
    colour = "steelblue"
  ) +
  labs(
    x = "Genome position (bp)",
    y = "Mean depth (X)"
  ) +
  scale_x_continuous(
    breaks = c(seq(0, 15051, 2000), 15051)
  ) +
  scale_y_continuous(
    expand = c(0, 0),
    breaks = seq(0, 1500, 200)
  ) +
  theme_linedraw() +
  theme(
    axis.text.x = element_text(
      face = "bold",
      size = 14
    ),
    axis.text.y = element_text(
      face = "bold",
      size = 10
    ),
    axis.title.x = element_text(
      face = "bold",
      size = 14
    ),
    axis.title.y = element_text(
      face = "bold",
      size = 14
    )
  )

ggsave(
  filename = "./0_svgs/depth_plot.svg",
  plot = plot_depth,
  width = 8 * 1.5, # inches
  height = 5 * 1.5, # inches
  units = "in"
)

### toxicology study

cerio_hb <- read_csv("./cerio_heartbeat.csv") %>%
  mutate(
    "beats_50_time" = `time till 50 beats`,
    exposure = `exposure (ug/l)`
  ) %>%
  select(
    timeframe,
    exposure,
    beats_50_time
  ) %>%
  mutate(
    bpm = (50 * 60) / beats_50_time)

cerio_hb$exposure <- factor(cerio_hb$exposure)

anova_mod <- aov(bpm ~ exposure, data = cerio_hb)

summary(anova_mod)

plot_hb <- ggplot(
  cerio_hb,
  aes(exposure, mean_bpm)
) +
  geom_line(
    linewidth = 0.3,
    color = "gray20"
  ) +
  geom_point(
    size = 3,
    mapping = aes(color = factor(exposure))
  ) +
  geom_errorbar(
    aes(
      ymin = mean_bpm - sd_bpm,
      ymax = mean_bpm + sd_bpm,
      color = factor(exposure)
    ),
    width = 0.005
  )  +
  scale_y_continuous(
    breaks = seq(300, 600, 50),
    limits = c(300, 600)
  ) +
  theme_linedraw() +
  labs(
    x = 'exposure (ug/L)',
    y = 'average BPM'
  ) +
  theme(
    legend.position = 'none',
    axis.text = element_text(
      size = 14,
      face = 'bold'
    ),
    axis.title = element_text(
      size = 14,
      face = 'bold'
    )
  ) +
  scale_color_manual(
    values = c(
      "0" = "#3177b5",
      "0.025" = "#235287",
      "0.05" = "#3177b5",
      "0.075" = "#131d5e",
      "0.1" = "#131d5e"
    )
  )

ggsave(
  './0_svgs/plot_hb.svg',
  plot = plot_hb,
  width = 7*1.5,
  height = 5*1.5
)

### misc codes

write_clip(
  dl_cerio_gff %>%
    filter(name == "nad4l") %>%
    select(sequence) %>%
    as.character()
)


# code for reading genbank gff3 file
cornuta_ref <- rtracklayer::import("1_ref_sequence_cerio/cerio_ref.gff3") %>%
  as.data.frame() %>%
  filter(type == "gene") %>%
  select(gene, start, end, width, strand) %>%
  arrange(start)