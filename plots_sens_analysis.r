library(hrbrthemes)
library(tidyverse)
library(tidyquant)
library(ggalt)
library(ggpattern)
library("haven")
library("ggplot2")
library("patchwork")
library(ggpubr)

setwd("C:/test_and_trace/")

load("C:/test_and_trace/20230324002907/20230324002907_df.RData")


ggplot(df, mapping = aes(x = test_interv, y = impact,
                        fill = test_non_comp_iso)) +
    geom_boxplot()

prev_labs <- c("Prevalence: 1%", "Prevalence: 5%", "Prevalence: 10%")
names(prev_labs) <- c("0.01", "0.05", "0.1")
cons_labs <- c("Consent: 100%", "Consent: 90%", "Consent: 80%")
names(cons_labs) <- c("0", "0.1", "0.2")
adh_labs <- c("ICR: 60%", "ICR: 80%", "ICR: 100%")
names(adh_labs) <- c("0.6", "0.8", "1")

levels(df$test_non_comp_iso) <- list("0%" = "0", "25%" = "2.5", "50%" =  "5")
levels(df$test_non_comp_reg) <- list("0%" = "0", "25%" = "2.5", "50%" =  "5")

mycols <- c("grey20", "grey40", "grey80",
        "#022F4E", "#216796", "#78c2f3",
        "#91311B", "#BC5627", "#FF9663", 
        "#096719", "#18895A", "#91DD8E")

gg <- ggplot(df, aes(x = test_interv, y = impact * 100,
        fill = (test_non_comp_reg : test_non_comp_iso)))
gg <- gg + geom_boxplot(width = 0.8) +
  scale_fill_manual(values = mycols, name = "Average Tests missed\nin a 30 day span\n(screening:isolating)") +
  facet_grid(prev ~ adherance, scales = "free",
  labeller = labeller(prev = prev_labs, adherance = adh_labs))
# gg

gg <- gg + labs(x = "Testing day interval", y = NULL, title = "Infectivity reduction (%)",
        subtitle = "Dependence on Prevalence and Isolation contacts reduction (ICR)")
gg <- gg + theme_bw(base_family = "Helvetica", base_size = 24)
gg <- gg + theme(plot.title = element_text(face = "bold"))
gg <- gg + theme(axis.ticks.x = element_blank())
gg <- gg + theme(plot.title = element_text(face = "bold", size = 36))
gg <- gg + theme(plot.subtitle = element_text(face = "italic",
            size = 22, margin = margin(b = 12)))
gg <- gg + theme(plot.caption = element_text(size = 7,
            margin = margin(t = 12), color = "#7a7d7e"))
gg <- gg + theme(legend.position =  "right", legend.title = element_text(size = 20))
gg

tiff("sens_prev_adherence.tiff",
    width = 35, height = 40, units = "cm", res = 300)
gg
dev.off()


gg2 <- ggplot(df, aes(x = test_interv, y = impact * 100,
        fill = (test_non_comp_reg : test_non_comp_iso)))
gg2 <- gg2 + geom_boxplot(width = 0.8) +
  scale_fill_manual(values = mycols, name = "Average Tests missed\nin a 30-day span\n(screening:isolating)") +
  facet_grid(non_consent ~ adherance, scales = "free",
  labeller = labeller(non_consent = cons_labs, adherance = adh_labs))
gg2

gg2 <- gg2 + labs(x = "Testing day interval", y = NULL, title = "Infectivity reduction (%)",
        subtitle = "Dependence on consent and isolation contacts reduction (ICR)")
gg2 <- gg2 + theme_bw(base_family = "Helvetica", base_size = 24)
gg2 <- gg2 + theme(plot.title = element_text(face = "bold"))
gg2 <- gg2 + theme(axis.ticks.x = element_blank())
gg2 <- gg2 + theme(plot.title = element_text(face = "bold", size = 36))
gg2 <- gg2 + theme(plot.subtitle = element_text(face = "italic",
            size = 22, margin = margin(b = 12)))
gg2 <- gg2 + theme(plot.caption = element_text(size = 7,
            margin = margin(t = 12), color = "#7a7d7e"))
gg2 <- gg2 + theme(legend.position =  "right", legend.title = element_text(size = 20))
gg2

tiff("sens_prev_adherence_consent.tiff",
    width = 35, height = 35, units = "cm", res = 300)
gg2
dev.off()

df2 <- df %>%
        filter(prev == 0.01, test_interv == 1)
strats <- df2$ins_value[1:6]
vv <- matrix(0, nrow = 9, ncol = length(strats))
for (i in 1 : length(strats)){
        print(i)
        ww1 <- intersect(intersect(which(df2$test_non_comp_iso == "0%"),
                        which(df2$test_non_comp_reg == "0%")),
                        which(df2$ins_value == strats[i]))
        ww2 <- intersect(intersect(which(df2$test_non_comp_iso == "0%"),
                        which(df2$test_non_comp_reg == "25%")),
                        which(df2$ins_value == strats[i]))
        ww3 <- intersect(intersect(which(df2$test_non_comp_iso == "0%"),
                        which(df2$test_non_comp_reg == "50%")),
                        which(df2$ins_value == strats[i]))
        ww4 <- intersect(intersect(which(df2$test_non_comp_iso == "25%"),
                        which(df2$test_non_comp_reg == "0%")),
                        which(df2$ins_value == strats[i]))
        ww5 <- intersect(intersect(which(df2$test_non_comp_iso == "25%"),
                        which(df2$test_non_comp_reg == "25%")),
                        which(df2$ins_value == strats[i]))
        ww6 <- intersect(intersect(which(df2$test_non_comp_iso == "25%"),
                        which(df2$test_non_comp_reg == "50%")),
                        which(df2$ins_value == strats[i]))
        ww7 <- intersect(intersect(which(df2$test_non_comp_iso == "50%"),
                        which(df2$test_non_comp_reg == "0%")),
                        which(df2$ins_value == strats[i]))
        ww8 <- intersect(intersect(which(df2$test_non_comp_iso == "50%"),
                        which(df2$test_non_comp_reg == "25%")),
                        which(df2$ins_value == strats[i]))
        ww9 <- intersect(intersect(which(df2$test_non_comp_iso == "50%"),
                        which(df2$test_non_comp_reg == "50%")),
                        which(df2$ins_value == strats[i]))
        vv[1, i] <- median(df2$impact[ww1])
        vv[2, i] <- median(df2$impact[ww2])
        vv[3, i] <- median(df2$impact[ww3])
        vv[4, i] <- median(df2$impact[ww4])
        vv[5, i] <- median(df2$impact[ww5])
        vv[6, i] <- median(df2$impact[ww6])
        vv[7, i] <- median(df2$impact[ww7])
        vv[8, i] <- median(df2$impact[ww8])
        vv[9, i] <- median(df2$impact[ww9])
}
for (i in 1:length(vv[,1])) {
        vv[i, ] <- vv[i, ] / max(vv[i,])
}
ff <- c(rep(strats[1], 9), rep(strats[2], 9), rep(strats[3], 9), rep(strats[4], 9), rep(strats[5], 9), rep(strats[6], 9))
new <- data.frame(Screening = rep(c(0,0,0,25,25,25,50,50,50),length(strats)),
                 Isolating = rep(c(0,25,50, 0,25,50,0,25,50), length(strats)),
                Strategy = ff, Infectivity_reduction = c(vv))
colnames(new) <- c("Screening", "Isolating", "Strategy" ,"Infectivity_reduction")

ggf <- ggplot(new, aes(x = as.factor(Screening): as.factor(Isolating), y = as.factor(Strategy))) +
    geom_raster(aes(fill = Infectivity_reduction )) +
    scico::scale_fill_scico(palette = "vik", name = " Normalised Infectivity Reduction\nAssuming daily screening interval and 1% prevalence") +
    labs(x = "Isolation contacts reduction(ICR)\nand non-consent to testing\n(ICR:non:consent)",
        y = "Testing strategy") +
    theme_bw(base_size = 24) +
    guides(fill = guide_legend(title.position = "bottom", title.hjust = .5, label.position = "top" )) +
    theme(legend.position = "bottom", legend.key.width = unit(5, "cm")) +
    theme(plot.title = element_text(face = "bold")) +
    theme(axis.ticks.x = element_blank()) +
    theme(plot.title = element_text(face = "bold", size = 30)) +
    theme(plot.subtitle = element_text(face = "italic",
            size = 22, margin = margin(b = 12)))
ggf

vv2 <- matrix(0, nrow = 9, ncol = length(strats))
for (i in 1 : length(strats)){
        print(i)
        ww1 <- intersect(intersect(which(df2$adherance == "0.6"),
                        which(df2$non_consent == "0")),
                        which(df2$ins_value == strats[i]))
        ww2 <- intersect(intersect(which(df2$adherance == "0.6"),
                        which(df2$non_consent == "0.1")),
                        which(df2$ins_value == strats[i]))
        ww3 <- intersect(intersect(which(df2$adherance == "0.6"),
                        which(df2$non_consent == "0.2")),
                        which(df2$ins_value == strats[i]))
        ww4 <- intersect(intersect(which(df2$adherance == "0.8"),
                        which(df2$non_consent == "0")),
                        which(df2$ins_value == strats[i]))
        ww5 <- intersect(intersect(which(df2$adherance == "0.8"),
                        which(df2$non_consent == "0.1")),
                        which(df2$ins_value == strats[i]))
        ww6 <- intersect(intersect(which(df2$adherance == "0.8"),
                        which(df2$non_consent == "0.2")),
                        which(df2$ins_value == strats[i]))
        ww7 <- intersect(intersect(which(df2$adherance == "1"),
                        which(df2$non_consent == "0")),
                        which(df2$ins_value == strats[i]))
        ww8 <- intersect(intersect(which(df2$adherance == "1"),
                        which(df2$non_consent == "0.1")),
                        which(df2$ins_value == strats[i]))
        ww9 <- intersect(intersect(which(df2$adherance == "1"),
                        which(df2$non_consent == "0.2")),
                        which(df2$ins_value == strats[i]))
        vv2[1, i] <- median(df2$impact[ww1])
        vv2[2, i] <- median(df2$impact[ww2])
        vv2[3, i] <- median(df2$impact[ww3])
        vv2[4, i] <- median(df2$impact[ww4])
        vv2[5, i] <- median(df2$impact[ww5])
        vv2[6, i] <- median(df2$impact[ww6])
        vv2[7, i] <- median(df2$impact[ww7])
        vv2[8, i] <- median(df2$impact[ww8])
        vv2[9, i] <- median(df2$impact[ww9])
}
for (i in 1:length(vv2[,1])) {
        vv2[i, ] <- vv2[i, ] / max(vv2[i,])
}
ff2 <- c(rep(strats[1], 9), rep(strats[2], 9), rep(strats[3], 9), rep(strats[4], 9), rep(strats[5], 9), rep(strats[6], 9))
new2 <- data.frame(Screening = rep(c(0.6,0.6,0.6,0.8,0.8,0.8,1,1,1),length(strats)),
                 Isolating = rep(c(0,0.1,0.2, 0,0.1,0.2,0,0.1,0.2), length(strats)),
                Strategy = ff2, Infectivity_reduction = c(vv2))
colnames(new2) <- c("Screening", "Isolating", "Strategy" ,"Infectivity_reduction")
ggf2 <- ggplot(new2, aes(x = as.factor(Screening): as.factor(Isolating), y = as.factor(Strategy))) +
    geom_raster(aes(fill = Infectivity_reduction)) +
#     scale_fill_gradientn(colours=c("#276ca4ea","#FFFFFFFF","#950b0b")) +
    scico::scale_fill_scico(palette = "vik", name = " ") +
    labs(x = "Isolation contacts reduction(ICR)\nand non-consent to testing\n(ICR:non:consent) ", 
        y = "Testing strategy") +
    theme_bw(base_size = 24) +
    theme(plot.title = element_text(face = "bold")) +
    theme(axis.ticks.x = element_blank()) +
    theme(plot.title = element_text(face = "bold", size = 30)) +
    theme(plot.subtitle = element_text(face = "italic",
            size = 22, margin = margin(b = 12)))

gopt <- ggarrange(ggf, ggf2, ncol = 2, nrow = 1, labels = c("C", "D"),
        common.legend = TRUE, legend = "bottom")

gg3 <- ggplot(df2, aes(x = ins_value, y = impact * 100,
        fill = (test_non_comp_reg : test_non_comp_iso)))
gg3 <- gg3 + geom_boxplot(width = 0.8) +
  scale_fill_manual(values = mycols,
    name = "Average tests missed\nin a 30-day span\n(screening:isolating)") #+
#   facet_grid(adherance ~ non_consent, scales = "free",
#   labeller = labeller(non_consent = cons_labs, adherance = adh_labs))
# gg3

gg3 <- gg3 + labs(x = "Testing strategy", y = "Infectivity reduction (%)")
gg3 <- gg3 + theme_bw(base_family = "Helvetica", base_size = 24)
gg3 <- gg3 + theme(plot.title = element_text(face = "bold"))
gg3 <- gg3 + theme(axis.ticks.x = element_blank())
gg3 <- gg3 + theme(plot.title = element_text(face = "bold", size = 36))
gg3 <- gg3 + theme(plot.subtitle = element_text(face = "italic",
            size = 22, margin = margin(b = 12)))
gg3 <- gg3 + theme(plot.caption = element_text(size = 7,
            margin = margin(t = 12), color = "#7a7d7e"))
gg3 <- gg3 + theme(legend.position =  "right", legend.title = element_text(size = 20))
gg3

tiff("sens_prev_adherence_consentv2.tiff",
    width = 40, height = 40, units = "cm", res = 300)
gg3
dev.off()

mycols2 <- c("#753c25", "#d6a33b", "#eae15e",
        "#046514", "#109e52", "#7bdf78",
        "grey20", "grey40", "grey80")

df4 <- df %>%
        filter(prev == 0.01, test_interv == 1)

gg4 <- ggplot(df2, aes(x = ins_value, y = impact * 100,
        fill = (adherance : non_consent)))
gg4 <- gg4 + geom_boxplot(width = 0.8) +
  scale_fill_manual(values = mycols2,
  name = "Isolation contacts reduction (ICR)\nand non-consent to testing\n(ICR:non-consent)") 
# gg4

gg4 <- gg4 + labs(x = "Testing strategy", y = NULL)
gg4 <- gg4 + theme_bw(base_family = "Helvetica", base_size = 24)
gg4 <- gg4 + theme(plot.title = element_text(face = "bold"))
gg4 <- gg4 + theme(axis.ticks.x = element_blank())
gg4 <- gg4 + theme(plot.title = element_text(face = "bold", size = 36))
gg4 <- gg4 + theme(plot.subtitle = element_text(face = "italic",
            size = 22, margin = margin(b = 12)))
gg4 <- gg4 + theme(plot.caption = element_text(size = 7,
            margin = margin(t = 12), color = "#7a7d7e"))
gg4 <- gg4 + theme(legend.position =  "right", legend.title = element_text(size = 20))
gg4


tiff("sens_prev_adherence_consentv32.tiff",
    width = 45, height = 30, units = "cm", res = 300)
g1 <- ggarrange(gg3 + theme(legend.position = "bottom") +
        guides(fill = guide_legend(nrow = 3, byrow = TRUE)), 
        gg4 + theme(legend.position = "bottom")  +
        guides(fill = guide_legend(nrow = 3, byrow = TRUE)),
        nrow = 1, ncol = 2, common.legend = FALSE,
        labels = c("A", "B"))
dev.off()


tiff("sens_fig6.tiff",
    width = 52, height = 52, units = "cm", res = 300)
ggarrange(g1, gopt,
        nrow = 2, ncol = 1, common.legend = FALSE)
dev.off()



reg_labs <- c("Screening adherence: 100%", "Screening adherence: 75%", "Screening adherence: 10%")
names(reg_labs) <- c("0%", "25%", "50%")
iso_labs <- c("Isolation adherence: 100%", "Isolation adherence: 75%", "Isolation adherence: 50%")
names(iso_labs) <- c("0%", "25%", "50%")

gg6 <- ggplot(df, aes(x = test_interv, y = impact * 100,
        fill = (adherance : non_consent)))
gg6 <- gg6 + geom_boxplot(width = 0.8) +
  facet_grid(test_non_comp_reg ~ test_non_comp_iso, scales = "free",
  labeller = labeller(test_non_comp_reg = reg_labs, test_non_comp_iso = iso_labs)) +
  scale_fill_manual(values = mycols2,
  name = "Isolation contacts reduction (ICR)\nand non-consent to testing\n(ICR:non-consent)") 
# gg6

gg6 <- gg6 + labs(x = "Testing day interval", y = NULL,
        title = "Infectivity reduction (%)",
        subtitle = "Dependence on Testing adherence assuming 1% Prevalence and daily screening")
gg6 <- gg6 + theme_bw(base_family = "Helvetica", base_size = 24)
gg6 <- gg6 + theme(plot.title = element_text(face = "bold"))
gg6 <- gg6 + theme(axis.ticks.x = element_blank())
gg6 <- gg6 + theme(plot.title = element_text(face = "bold", size = 36))
gg6 <- gg6 + theme(plot.subtitle = element_text(face = "italic",
            size = 22, margin = margin(b = 12)))
gg6 <- gg6 + theme(plot.caption = element_text(size = 7,
            margin = margin(t = 12), color = "#7a7d7e"))
gg6 <- gg6 + theme(legend.position =  "right", legend.title = element_text(size = 20)) 
gg6

tiff("sens_prev_adherence_consentv13.tiff",
    width = 40, height = 40, units = "cm", res = 300)
gg6 + theme(legend.position = "top")
dev.off()



reg2i14 <- read.csv("foi_regular_2_isolation_14.csv", header = TRUE)
reg7i1 <- read.csv("foi_regular_7_isolation_1.csv", header = TRUE)
reg7i7 <- read.csv("foi_regular_7_isolation_7.csv", header = TRUE)
reg7i14 <- read.csv("foi_regular_7_isolation_14.csv", header = TRUE)
reg2i1 <- read.csv("foi_regular_2_isolation_1.csv", header = TRUE)
reg2i7 <- read.csv("foi_regular_2_isolation_7.csv", header = TRUE)
reg1i14 <- read.csv("foi_regular_1_isolation_14.csv", header = TRUE)
reg1i7 <- read.csv("foi_regular_1_isolation_7.csv", header = TRUE)
reg1i1 <- read.csv("foi_regular_1_isolation_1.csv", header = TRUE)

data_foi <- rbind(reg1i1, reg1i7, reg1i14,
                reg2i1, reg2i7, reg2i14,
                reg7i1, reg7i7, reg7i14)

data_foi$group <- c(rep("RdId", length(reg1i1$age_group)),
                    rep("RdIw", length(reg1i1$age_group)),
                    rep("RdI14", length(reg1i1$age_group)),
                    rep("R3wId", length(reg1i1$age_group)),
                    rep("R3wIw", length(reg1i1$age_group)),
                    rep("R3wI14", length(reg1i1$age_group)),
                    rep("RwId", length(reg1i1$age_group)),
                    rep("RwIw", length(reg1i1$age_group)),
                    rep("RwI14", length(reg1i1$age_group)))

data_foi$age_group <- as.factor(data_foi$age_group)
levels(data_foi$age_group) <- list("0-4" = "1", "5-9" = "2", "10-14" =  "3",
                                "15-19" = "4", "20-24" = "5", "25-34" =  "6",
                                "35-44" = "7", "45-54" = "8", "55-64" =  "9",
                                "65+" = "10")

gg5 <- ggplot(data_foi, aes(x = age_group, y = group)) +
    geom_raster(aes(fill = FOI_impact * 100)) +
    # scale_fill_viridis_c(option = "inferno", name = "") +
    scico::scale_fill_scico(palette = "vik", name = "") +
    labs(x = "Age group", y = "Testing strategy",
        title = "Force of infection reduction per age group (%)",
        subtitle = "Assuming perfect testing adherence") +
    theme_bw(base_size = 24) +
    theme(plot.title = element_text(face = "bold")) +
    theme(axis.ticks.x = element_blank()) +
    theme(plot.title = element_text(face = "bold", size = 30)) +
    theme(plot.subtitle = element_text(face = "italic",
            size = 22, margin = margin(b = 12)))
gg5
tiff("foi_reductionv4.tiff",
    width = 30, height = 25, units = "cm", res = 300)
gg5
dev.off()

# reg2i14 <- read.csv("aim2_foi_regular_2_isolation_14.csv", header = TRUE)
# reg7i1 <- read.csv("aim2_foi_regular_7_isolation_1.csv", header = TRUE)
# reg7i7 <- read.csv("aim2_foi_regular_7_isolation_7.csv", header = TRUE)
# reg7i14 <- read.csv("aim2_foi_regular_7_isolation_14.csv", header = TRUE)
# reg2i1 <- read.csv("aim2_foi_regular_2_isolation_1.csv", header = TRUE)
# reg2i7 <- read.csv("aim2_foi_regular_2_isolation_7.csv", header = TRUE)
# reg1i14 <- read.csv("aim2_foi_regular_1_isolation_14.csv", header = TRUE)
# reg1i7 <- read.csv("aim2_foi_regular_1_isolation_7.csv", header = TRUE)
# reg1i1 <- read.csv("aim2_foi_regular_1_isolation_1.csv", header = TRUE)

# data_foi <- rbind(reg1i1, reg1i7, reg1i14,
#                 reg2i1, reg2i7, reg2i14,
#                 reg7i1, reg7i7, reg7i14)

# data_foi$group <- c(rep("RdId", length(reg1i1$age_group)),
#                     rep("RdIw", length(reg1i1$age_group)),
#                     rep("RdI14", length(reg1i1$age_group)),
#                     rep("R3wId", length(reg1i1$age_group)),
#                     rep("R3wIw", length(reg1i1$age_group)),
#                     rep("R3wI14", length(reg1i1$age_group)),
#                     rep("RwId", length(reg1i1$age_group)),
#                     rep("RwIw", length(reg1i1$age_group)),
#                     rep("RwI14", length(reg1i1$age_group)))

# data_foi$age_group <- as.factor(data_foi$age_group)
# levels(data_foi$age_group) <- list("0-4" = "1", "5-9" = "2", "10-14" =  "3",
#                                 "15-19" = "4", "20-24" = "5", "25-34" =  "6",
#                                 "35-44" = "7", "45-54" = "8", "55-64" =  "9",
#                                 "65+" = "10")

# gg55 <- ggplot(data_foi, aes(x = age_group, y = group)) +
#     geom_raster(aes(fill = FOI_impact * 100)) +
#     # scale_fill_viridis_c(option = "inferno", name = "") +
#     scico::scale_fill_scico(palette = "bilbao", name = "") +
#     labs(x = "Age group", y = "Testing strategy",
#         title = "Force of infection reduction per age group (%)",
#         subtitle = "Assuming perfect testing adherence") +
#     theme_bw(base_size = 24) +
#     theme(plot.title = element_text(face = "bold")) +
#     theme(axis.ticks.x = element_blank()) +
#     theme(plot.title = element_text(face = "bold", size = 30)) +
#     theme(plot.subtitle = element_text(face = "italic",
#             size = 22, margin = margin(b = 12)))
# gg55

# ggarrange(gg5, gg55)



# asmq<-model_comp[model_comp$TACT=="ASMQ-PPQ",]
# alaq<-model_comp[model_comp$TACT=="ALAQ",]
library(dampack)

df11 <- df
dff <- df11
dff[, 1] <- as.numeric(dff[, 1])
dff[, 2] <- as.numeric(dff[, 2])
dff[, 3] <- as.numeric(dff[, 3])
dff[, 4] <- as.numeric(dff[, 4])
dff[, 5] <- as.numeric(dff[, 5])
dff[, 6] <- as.numeric(dff[, 6])

colnames(dff)[1:6] <- c("Isolation_testing_adherence",
            "Screening_adherence",
            "Isolation_contact_reduction",
            "Non_consent_to_testing",
            "Prevalence",
            "Screening_day_interval")

i14 <- dff[dff$ins_value == "i14", ]
i7 <- dff[dff$ins_value == "i7", ]
n10 <- dff[dff$ins_value == "n10", ]
n20 <- dff[dff$ins_value == "n20", ]
s1 <- dff[dff$ins_value == "s1", ]
s4 <- dff[dff$ins_value == "s4", ]


lmm <- list(drugs = c("i14", "i7", "n10", "n20", "s1", "s4"),
        parameters = i14[, 1:2],
        outputs = cbind(i14$impact*100/i14$iso_days_ppt, i7$impact*100/i14$iso_days_ppt,
                n10$impact*100/i14$iso_days_ppt, n20$impact*100/i14$iso_days_ppt,
                s1$impact*100/i14$iso_days_ppt, s4$impact*100/i14$iso_days_ppt),
        cost = cbind(i14$iso_days_ppt, i7$iso_days_ppt, 
        n10$iso_days_ppt, n20$iso_days_ppt,
        s1$iso_days_ppt, s4$iso_days_ppt))
lmm2 <- list(drugs = c("i14", "i7", "n10", "n20", "s1", "s4"),
        parameters = i14[, 1:2],
        outputs = cbind(i14$impact, i7$impact,
                n10$impact, n20$impact,
                s1$impact, s4$impact),
        cost = cbind(i14$iso_days_ppt, i7$iso_days_ppt, 
        n10$iso_days_ppt, n20$iso_days_ppt,
        s1$iso_days_ppt, s4$iso_days_ppt))
lmm3 <- list(drugs = c("i14", "i7", "n10", "n20", "s1", "s4"),
        parameters = i14[, 1:2],
        outputs = cbind(i14$impact*100/i14$etests, i7$impact*100/i14$etests,
                n10$impact*100/i14$etests, n20$impact*100/i14$etests,
                s1$impact*100/i14$etests, s4$impact*100/i14$etests),
        cost = cbind(i14$iso_days_ppt, i7$iso_days_ppt,
        n10$iso_days_ppt, n20$iso_days_ppt,
        s1$iso_days_ppt, s4$iso_days_ppt))
psa_obj2 <- make_psa_obj(cost = lmm$cost,
                         effectiveness = lmm$outputs,
                         parameters = lmm$parameters,
                         strategies = lmm$drugs,
                         currency = "$")
psa_obj22 <- make_psa_obj(cost = lmm2$cost,
                         effectiveness = lmm2$outputs,
                         parameters = lmm2$parameters,
                         strategies = lmm2$drugs,
                         currency = "$")
psa_obj222 <- make_psa_obj(cost = lmm3$cost,
                         effectiveness = lmm3$outputs,
                         parameters = lmm3$parameters,
                         strategies = lmm3$drugs,
                         currency = "$")

o1 <- owsa(psa_obj2)
o11 <- owsa(psa_obj22)
o111 <- owsa(psa_obj222)
plot(o1)
owsa_opt_strat(o1)
owsa_opt_strat(o11)
owsa_opt_strat(o111)

lmm22 <- list(drugs = c("i14", "i7", "n10", "n20", "s1", "s4"),
        parameters = i14[, 1:6],
        outputs = cbind(i14$impact, i7$impact,
                n10$impact, n20$impact,
                s1$impact, s4$impact),
        cost = cbind(i14$iso_days_ppt, i7$iso_days_ppt, 
        n10$iso_days_ppt, n20$iso_days_ppt,
        s1$iso_days_ppt, s4$iso_days_ppt))
psa_obj202 <- make_psa_obj(cost = lmm22$cost,
                         effectiveness = lmm22$outputs,
                         parameters = lmm22$parameters,
                         strategies = lmm22$drugs,
                         currency = "$")
o <- owsa(psa_obj202)
pl1 <- owsa_tornado(o) + scale_fill_manual(name = "",
        values = c("#f5a14c", "#2c7bb6")) +
        xlab("") + ylab("Infectivity reduction") +
        theme_bw(base_size = 18)

lmm212 <- list(drugs = c("i14", "i7", "n10", "n20", "s1", "s4"),
        parameters = i14[, 1:6],
        outputs = cbind(i14$impact*100/i14$etests, i7$impact*100/i14$etests,
                n10$impact*100/i14$etests, n20$impact*100/i14$etests,
                s1$impact*100/i14$etests, s4$impact*100/i14$etests),
        cost = cbind(i14$iso_days_ppt, i7$iso_days_ppt, 
        n10$iso_days_ppt, n20$iso_days_ppt,
        s1$iso_days_ppt, s4$iso_days_ppt))
psa_obj212 <- make_psa_obj(cost = lmm212$cost,
                         effectiveness = lmm212$outputs,
                         parameters = lmm212$parameters,
                         strategies = lmm212$drugs,
                         currency = "$")
o12 <- owsa(psa_obj212)
pl12 <- owsa_tornado(o12) + scale_fill_manual(name = "",
    values = c("#f5a14c", "#2c7bb6")) +
    xlab("") + ylab("Testing efficiency") +
        theme_bw(base_size = 18)

lmm222 <- list(drugs = c("i14", "i7", "n10", "n20", "s1", "s4"),
        parameters = i14[, 1:6],
        outputs = cbind(i14$impact*100/i14$iso_days_ppt, i7$impact*100/i14$iso_days_ppt,
                n10$impact*100/i14$iso_days_ppt, n20$impact*100/i14$iso_days_ppt,
                s1$impact*100/i14$iso_days_ppt, s4$impact*100/i14$iso_days_ppt),
        cost = cbind(i14$iso_days_ppt, i7$iso_days_ppt,
        n10$iso_days_ppt, n20$iso_days_ppt,
        s1$iso_days_ppt, s4$iso_days_ppt))
psa_obj222 <- make_psa_obj(cost = lmm222$cost,
                         effectiveness = lmm222$outputs,
                         parameters = lmm222$parameters,
                         strategies = lmm222$drugs,
                         currency = "$")
o122 <- owsa(psa_obj222)
pl13 <- owsa_tornado(o122) + scale_fill_manual(name = "",
    values = c("#f5a14c", "#2c7bb6")) +
    xlab("") + ylab("Isolation efficiency") +
        theme_bw(base_size = 18)


lmm <- list(drugs = c("i14", "i7", "n10", "n20", "s1", "s4"),
        parameters = i14[, 1:6],
        outputs = cbind(i14$etests, i7$etests, n10$etests, n20$etests,
        s1$etests, s4$etests))
psa_obj3 <- make_psa_obj(cost = lmm$cost,
                         effectiveness = lmm$outputs,
                         parameters = lmm$parameters,
                         strategies = lmm$drugs,
                         currency = "$")
o2 <- owsa(psa_obj3)
pl2 <- owsa_tornado(o2) + scale_fill_manual(name = "",
    values = c("#fdae61", "#2c7bb6")) +
    xlab("") + ylab("Tests per person per month") +
        theme_bw(base_size = 18)

lmm <- list(drugs = c("i14", "i7", "n10", "n20", "s1", "s4"),
        parameters = i14[, 1:6],
        outputs = cbind(i14$iso_days_ppt, i7$iso_days_ppt, n10$iso_days_ppt, 
        n20$iso_days_ppt, s1$iso_days_ppt, s4$iso_days_ppt))
psa_obj4 <- make_psa_obj(cost = lmm$outputs,
                         effectiveness = lmm$outputs,
                         parameters = lmm$parameters,
                         strategies = lmm$drugs,
                         currency = "$")
o3 <- owsa(psa_obj4)
pl3 <- owsa_tornado(o3) + scale_fill_manual(name = "",
    values = c("#fdae61", "#2c7bb6")) +
    xlab("") + ylab("Isolation days per person per month") +
        theme_bw(base_size = 18)


tiff("tornado.tiff",
    width = 38, height = 27, units = "cm", res = 300)
ggarrange(pl1, pl2, pl3, pl12, pl13, nrow = 3, ncol = 2, common.legend = TRUE) 
dev.off()


tiff("optimal.tiff",
    width = 44, height = 17, units = "cm", res = 300)
owsa_opt_strat(o111)
dev.off()


