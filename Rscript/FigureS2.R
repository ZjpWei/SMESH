# =============================================================================
#   Figure S2 - simulation: signature-type-specific detection, input summary statistics
# =============================================================================
#
#  Reads the stage-2 replicates in ./Simulation/Sim_CRC_stage2/ and writes
#  two panels to ./Simulation/Figure/:
#    SFig2_A.png  precision and recall for shared signatures
#    SFig2_B.png  precision and recall for cluster-specific signatures,
#                 scenarios 2-5
#  Run from the project root: Rscript Rscript/FigureS2.R
# =============================================================================

  library('ggplot2')
  library("tidyverse")
  library("ggtext")

  rm(list = ls())

  ## Stage-2 results ----
  ## Analysis/2_simulation_stage2.R writes one file per method and replicate,
  ## prefixed by the method: palm_res_..., ancombc2_res_..., linda_res_...,
  ## maaslin3_res_....  The `method` column of result_mat identifies the method.
  data.loc.L10 <- "./Simulation/Sim_CRC_stage2/"
  prefixes <- c("palm", "ancombc2", "linda", "maaslin3")

  PRC_all <- NULL
  for(Ka in c(0.1, 0.2, 0.3, 0.4)){
    for(scenario in 1:5){
      PRC_tmp <- NULL
      for(s in 1:50){
        for(pf in prefixes){
          f <- paste0(data.loc.L10, pf, "_res_Ka", Ka, "_pos0.6_u0_scenario",
                      scenario, "_s", s, ".Rdata")
          if(file.exists(f)){
            load(f)
            PRC_tmp <- rbind(PRC_tmp, result_mat)
          }
        }
      }
      if(is.null(PRC_tmp))
        stop("no stage-2 replicates found under ", data.loc.L10,
             " -- extract Simulation/Sim_CRC_stage2.tar.gz first")
      PRC_tmp$scenario <- paste0("Scenario ", scenario)
      PRC_tmp$Ka <- as.character(Ka)
      PRC_all <- rbind(PRC_all, PRC_tmp)
    }
  }
  PRC_all$Method <- factor(PRC_all$method, levels = c("SMESH-PALM", "SMESH-ANCOMBC2", "SMESH-LinDA", "SMESH-MaAsLin3"),
                           labels = c("PALM", "ANCOMBC2", "LinDA", "MaAsLin3"))

  ## Panel A: shared signatures, mean and SD over replicates ----
  PRC_sum <- PRC_all %>%
    group_by(scenario, Ka, Method) %>%
    summarise(
      mean_P = mean(Precision_hom, na.rm = TRUE),
      sd_P   = sd(Precision_hom,  na.rm = TRUE),
      mean_R = mean(Recall_hom, na.rm = TRUE),
      sd_R   = sd(Recall_hom,  na.rm = TRUE),
      .groups = "drop"
    )

  p.precison <- PRC_sum %>%
    ggplot(aes(x = Ka, y = mean_P, color = Method, group = Method)) +
    geom_line(linewidth = 0.8, position = position_dodge(width = 0.4)) +
    geom_point(size = 1.5, position = position_dodge(width = 0.4)) +
    geom_errorbar(
      aes(ymin = pmax(mean_P - sd_P, 0.4), ymax = pmin(mean_P + sd_P, 1)),
      width = 0.15,
      position = position_dodge(width = 0.4)
    ) +
    facet_grid(~scenario) +
    scale_y_continuous(
      limits = c(0.4, 1),
      breaks = c(0.4, 0.6, 0.8, 1.0),
      labels = scales::number_format(accuracy = 0.01)
    ) +
    xlab("Proportion of true signatures") +
    ylab("Precision") +
    scale_color_manual(
      name = "SMESH input summary statistics",
      breaks = c("PALM", "ANCOMBC2", "LinDA", "MaAsLin3"),
      values = c("red", "brown", "pink", "#C77CFF")
    ) +
    theme_bw() +
    theme(
      plot.title = element_blank(),
      axis.title.y = element_text(size = 18),
      axis.title.x = element_blank(),
      axis.text.y = element_text(size = 18),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line = element_line(colour = "black"),

      panel.grid.major = element_line(colour = "white", linetype = "dotted"),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(colour = "black", fill = NA),
      panel.background = element_rect(fill = "white"),

      legend.position = "bottom",
      legend.box = "vertical",
      legend.title = element_text(size = 18),
      legend.text = element_text(size = 18),
      strip.text = element_markdown(size = 18),
      legend.key.width = unit(1.5, "cm")
    ) +
    guides(color = guide_legend(order = 1, nrow = 1))

  p.recall <- PRC_sum %>%
    ggplot(aes(x = Ka, y = mean_R, color = Method, group = Method)) +
    geom_line(linewidth = 0.8, position = position_dodge(width = 0.4)) +
    geom_point(size = 1.5, position = position_dodge(width = 0.4)) +
    geom_errorbar(
      aes(ymin = pmax(mean_R - sd_R, 0), ymax = pmin(mean_R + sd_R, 1)),
      width = 0.15,
      position = position_dodge(width = 0.4)
    ) +
    facet_grid(~scenario) +
    ylim(0, 1) +
    xlab("Proportion of true signatures") +
    ylab("Recall") +
    scale_color_manual(
      name = "SMESH input summary statistics",
      breaks = c("PALM", "ANCOMBC2", "LinDA", "MaAsLin3"),
      values = c("red", "brown", "pink", "#C77CFF")
    ) +
    theme_bw() +
    theme(
      plot.title = element_blank(),
      axis.title.y = element_text(size = 18),
      axis.title.x = element_text(size = 18),
      axis.text = element_text(size = 18),
      axis.line = element_line(colour = "black"),

      panel.border = element_rect(colour = "black", fill = NA),
      panel.background = element_rect(fill = "white"),
      panel.grid.major = element_line(colour = "white", linetype = "dotted"),
      panel.grid.minor = element_blank(),

      legend.position = "bottom",
      legend.box = "vertical",
      legend.title = element_blank(),
      legend.text = element_text(size = 18),
      strip.text = element_blank(),
      legend.key.width = unit(1.5, "cm")
    ) +
    guides(color = guide_legend(order = 1, nrow = 1))

  g_A <- ggpubr::ggarrange(p.precison, p.recall, ncol = 1, common.legend = TRUE,
                           heights = c(1, 1.1), legend = "none")

  ggsave(
    filename = "./Simulation/Figure/SFig2_A.png",
    plot = g_A,
    width = 350,
    height = 150,
    units = "mm",
    dpi = 300
  )

  ## Panel B: cluster-specific signatures, mean and SD over replicates ----
  ## Scenario 1 has a single true cluster and no cluster-specific signatures.
  PRC_sum <- PRC_all %>%
    group_by(scenario, Ka, Method) %>%
    summarise(
      mean_P = mean(Precision_het, na.rm = TRUE),
      sd_P   = sd(Precision_het,  na.rm = TRUE),
      mean_R = mean(Recall_het, na.rm = TRUE),
      sd_R   = sd(Recall_het,  na.rm = TRUE),
      .groups = "drop"
    ) %>% dplyr::filter(scenario != "Scenario 1")

  p.precison <- PRC_sum %>%
    ggplot(aes(x = Ka, y = mean_P, color = Method, group = Method)) +
    geom_line(linewidth = 0.8, position = position_dodge(width = 0.4)) +
    geom_point(size = 1.5, position = position_dodge(width = 0.4)) +
    geom_errorbar(
      aes(ymin = pmax(mean_P - sd_P, 0), ymax = pmin(mean_P + sd_P, 1)),
      width = 0.15,
      position = position_dodge(width = 0.4)
    ) +
    facet_grid(~scenario) +
    ylim(0, 1) +
    xlab("Proportion of true signatures") +
    ylab("Precision") +
    scale_color_manual(
      name = "SMESH input summary statistics",
      breaks = c("PALM", "ANCOMBC2", "LinDA", "MaAsLin3"),
      values = c("red", "brown", "pink", "#C77CFF")
    ) +
    theme_bw() +
    theme(
      plot.title = element_blank(),
      axis.title.y = element_text(size = 18),
      axis.title.x = element_blank(),
      axis.text.y = element_text(size = 18),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line = element_line(colour = "black"),

      panel.grid.major = element_line(colour = "white", linetype = "dotted"),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(colour = "black", fill = NA),
      panel.background = element_rect(fill = "white"),

      legend.position = "bottom",
      legend.box = "vertical",
      legend.title = element_text(size = 18),
      legend.text = element_text(size = 18),
      strip.text = element_markdown(size = 18),
      legend.key.width = unit(1.5, "cm")
    ) +
    guides(color = guide_legend(order = 1, nrow = 1))

  p.recall <- PRC_sum %>%
    ggplot(aes(x = Ka, y = mean_R, color = Method, group = Method)) +
    geom_line(linewidth = 0.8, position = position_dodge(width = 0.4)) +
    geom_point(size = 1.5, position = position_dodge(width = 0.4)) +
    geom_errorbar(
      aes(ymin = pmax(mean_R - sd_R, 0), ymax = pmin(mean_R + sd_R, 1)),
      width = 0.15,
      position = position_dodge(width = 0.4)
    ) +
    facet_grid(~scenario) +
    ylim(0, 1) +
    xlab("Proportion of true signatures") +
    ylab("Recall") +
    scale_color_manual(
      name = "SMESH input summary statistics",
      breaks = c("PALM", "ANCOMBC2", "LinDA", "MaAsLin3"),
      values = c("red", "brown", "pink", "#C77CFF")
    ) +
    theme_bw() +
    theme(
      plot.title = element_blank(),
      axis.title.y = element_text(size = 18),
      axis.title.x = element_text(size = 18),
      axis.text = element_text(size = 18),
      axis.line = element_line(colour = "black"),

      panel.border = element_rect(colour = "black", fill = NA),
      panel.background = element_rect(fill = "white"),
      panel.grid.major = element_line(colour = "white", linetype = "dotted"),
      panel.grid.minor = element_blank(),

      legend.position = "bottom",
      legend.box = "vertical",
      legend.title = element_blank(),
      legend.text = element_text(size = 18),
      strip.text = element_blank(),
      legend.key.width = unit(1.5, "cm")
    ) +
    guides(color = guide_legend(order = 1, nrow = 1))

  g_B <- ggpubr::ggarrange(p.precison, p.recall, ncol = 1, common.legend = TRUE,
                           heights = c(1, 1.1), legend = "none")

  ggsave(
    filename = "./Simulation/Figure/SFig2_B.png",
    plot = g_B,
    width = 280,
    height = 150,
    units = "mm",
    dpi = 300
  )

