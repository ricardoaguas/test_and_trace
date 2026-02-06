library(ggplot2)
library(ggnewscale)
library(cowplot)
library(ggalluvial)
library(patchwork)
library(reshape2)
library(RColorBrewer)
library(ggpubr)
library(cluster)
library(SciViews)
library(gridExtra)
library(factoextra)
library(adegenet)
library(klaR)
library(ggord)
library(ade4)
library(ggrepel)
library(ggDoE)


setwd("C:/test_and_trace/")

d2d <- as.matrix(read.csv("infectivity_res.csv", header = TRUE))
dd <- reshape2::melt(as.data.frame(d2d))
dd$variable <- c("RdId", "R3wId", "RwId", "RbwId",
    "RdI7lfd", "R3wI7lfd", "RwI7lfd", "RbwI7lfd",
    "RdI7pcr", "R3wI7pcr", "RwI7pcr", "RbwI7pcr",
    "RdI14", "R3wI14", "RwI14", "RbwI14"
    )

d3d <- as.matrix(read.csv("isolation_res.csv", header = TRUE))
dd2 <- reshape2::melt(as.data.frame(d3d))
dd2$variable <- c("RdId", "R3wId", "RwId", "RbwId",
    "RdI7lfd", "R3wI7lfd", "RwI7lfd", "RbwI7lfd",
    "RdI7pcr", "R3wI7pcr", "RwI7pcr", "RbwI7pcr",
    "RdI14", "R3wI14", "RwI14", "RbwI14"
    )

d4d <- as.matrix(read.csv("testing_res.csv", header = TRUE))
dd3 <- reshape2::melt(as.data.frame(d4d))
dd3$variable <- c("RdId", "R3wId", "RwId", "RbwId",
    "RdI7lfd", "R3wI7lfd", "RwI7lfd", "RbwI7lfd",
    "RdI7pcr", "R3wI7pcr", "RwI7pcr", "RbwI7pcr",
    "RdI14", "R3wI14", "RwI14", "RbwI14"
    )

d5d <- as.matrix(read.csv("testing_numbers.csv", header = TRUE))
dd4 <- reshape2::melt(as.data.frame(d5d))
dd4$variable <- c("RdId", "R3wId", "RwId", "RbwId",
    "RdI7lfd", "R3wI7lfd", "RwI7lfd", "RbwI7lfd",
    "RdI7pcr", "R3wI7pcr", "RwI7pcr", "RbwI7pcr",
    "RdI14", "R3wI14", "RwI14", "RbwI14"
    )

lfd_num <- as.matrix(read.csv("lfd_numbers.csv", header = TRUE))
lfd <- reshape2::melt(as.data.frame(lfd_num))
lfd$variable <- c("RdId", "R3wId", "RwId", "RbwId",
    "RdI7lfd", "R3wI7lfd", "RwI7lfd", "RbwI7lfd",
    "RdI7pcr", "R3wI7pcr", "RwI7pcr", "RbwI7pcr",
    "RdI14", "R3wI14", "RwI14", "RbwI14"
    )
lfd$Test <- rep("LFD", length(lfd$value))

pcr_num <- as.matrix(read.csv("pcr_numbers.csv", header = TRUE))
pcr <- reshape2::melt(as.data.frame(pcr_num))
pcr$variable <- c("RdId", "R3wId", "RwId", "RbwId",
    "RdI7lfd", "R3wI7lfd", "RwI7lfd", "RbwI7lfd",
    "RdI7pcr", "R3wI7pcr", "RwI7pcr", "RbwI7pcr",
    "RdI14", "R3wI14", "RwI14", "RbwI14"
    )
pcr$Test <- rep("PCR", length(pcr$value))
tdata <- rbind(lfd, pcr)

tiff("phases.tiff", width = 55, height = 22, units = "cm", res = 200)
ggplot(tdata, aes(x = variable, y  = value, fill = Test)) +
  geom_bar(position = "stack", stat = "identity") +
  theme_minimal() + geom_hline(yintercept = 4.2) +
  geom_hline(yintercept = 14.5) +
  geom_text(position = position_stack(vjust = 0.5),
                    label = tdata$value, size = 7) +
  geom_text(aes(x = 17.2, y = 9.5), label = "Phase 2", size = 8) +
  geom_text(aes(x = 17.2, y = 2.5), label = "Phase 1", size = 8) +
  geom_text(aes(x = 17.2, y = 25), label = "Phase 3", size = 8) +
  expand_limits(x = c(0, 19)) +
  scale_fill_hue(h = c(75, 200)) +
  theme(legend.position = "top", legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
  axis.title.x = element_blank(),
  axis.title.y = element_blank(),
  axis.ticks.y = element_blank(),
  axis.text.y = element_blank(),
  panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
  text = element_text(size = 24),
  panel.background = element_blank())
dev.off()

ggplot(dd4, aes(x = variable, y  = value, fill = dd$value)) +
  geom_bar(position = "stack", stat = "identity") +
  theme_void() + geom_hline(yintercept = 4.2) + geom_hline(yintercept = 14.5) +
  geom_text(hjust = "outside", label = dd3$value, size = 8) +
  geom_text(aes(x = 9.1, y = 13.5), label = "Phase 2", size = 8) +
  geom_text(aes(x = 9.1, y = 3.5), label = "Phase 1", size = 8) +
  geom_text(aes(x = 9.1, y = 30), label = "Phase 3", size = 8)



# dd$value <- (dd$value - mean(dd$value)) / (max(dd$valuedd3$value <- floor(dd3$value)
ggplot(dd4, aes(x = variable, y  = value, fill = variable)) +
  geom_bar(stat = "identity") +
  theme_void() + geom_hline(yintercept = 4.2) + geom_hline(yintercept = 14.5) +
  geom_text(hjust = "outside", label = dd3$value, size = 8) +
  geom_text(aes(x = 9.1, y = 13.5), label = "Phase 2", size = 8) +
  geom_text(aes(x = 9.1, y = 3.5), label = "Phase 1", size = 8) +
  geom_text(aes(x = 9.1, y = 30), label = "Phase 3", size = 8)


# dd2$value <- (dd2$value - mean(dd2$value)) / (max(dd2$value) - min(dd2$value))
# dd3$value <- (dd3$value - mean(dd3$value)) / (max(dd3$value) - min(dd3$value))

dd$value <- dd$value / (sum(dd$value))
dd2$value <- dd2$value  / (sum(dd2$value))
dd3$value <- dd3$value  / (sum(dd3$value))

data <- rbind(dd, dd2, dd3)
data$Var2 <- c( rep("Isolation efficiency", 16), rep("Testing efficiency", 16), rep("Infectivity reduction", 16))
colnames(data) <- c("Var1", "value", "Var2")

data$Var1 <- as.factor(data$Var1)
data$Var2 <- as.factor(data$Var2)

ff = dd[-seq(4, nrow(dd), 4), ]
ff2 = dd2[-seq(4, nrow(dd2), 4), ]
ff3 = dd3[-seq(4, nrow(dd3), 4), ]

ff$value <- ff$value / (sum(ff$value))
ff2$value <- ff2$value  / (sum(ff2$value))
ff3$value <- ff3$value  / (sum(ff3$value))

data2 <- rbind(ff, ff2[,-3], ff3[,-3])
data2$Var2 <- c( rep("Isolation efficiency", 12), rep("Testing efficiency", 12), rep("Infectivity reduction", 12))
colnames(data2) <- c("Var1", "value", "Var2")

data2$Var1 <- as.factor(data2$Var1)
data2$Var2 <- as.factor(data2$Var2)


################       Clustering analysis       ######################################################

data3 <- cbind(dd, dd2$value, dd3$value)
colnames(data3) <- c("variable", "Infectivity_reduction", "Isolation_efficiency", "Testing_efficiency")
# Initialize total within sum of squares error: wss
wss <- 0
# For 1 to 15 cluster centers
for (i in 1:15) {
  km.out <- kmeans(data3[,-1], centers = i, nstart = 20)
  # Save total within sum of squares to wss variable
  wss[i] <- km.out$tot.withinss
}
# Plot total within sum of squares vs. number of clusters
plot(1:15, wss, type = "b",
     xlab = "Number of Clusters",
     ylab = "Within groups sum of squares")
dd <- as.data.frame(cbind(1:15, wss))
colnames(dd) <- c("clusters", "wss")

tiff("clust_number.tiff", width = 20, height = 20, units = "cm", res = 200)
ggplot(data = dd, aes(x = clusters, y = wss)) + geom_line(col = "black", linetype = "dashed") +
  geom_point(size = 4) +  
  labs(x = "Number of clusters", y = "Within groups sum of squares", title = "") +
  theme_ipsum(base_size = 14, axis_title_size = 16) 
dev.off()

k3 <- kmeans(data3[, -1], centers = 3, nstart = 25)
k4 <- kmeans(data3[, -1], centers = 4, nstart = 25)
k5 <- kmeans(data3[, -1], centers = 5, nstart = 25)
k6 <- kmeans(data3[, -1], centers = 6, nstart = 25)

# plots to compare
p2 <- fviz_cluster(k3, geom = "point",  data = data3[, -1]) + ggtitle("k = 3")
p3 <- fviz_cluster(k4, geom = "point",  data = data3[, -1]) + ggtitle("k = 4")
p4 <- fviz_cluster(k5, geom = "point",  data = data3[, -1]) + ggtitle("k = 5")
p5 <- fviz_cluster(k6, geom = "point",  data = data3[, -1]) + ggtitle("k = 6")
grid.arrange(p2, p3, p4, p5, nrow = 2)

p3 + geom_text(size = 6, label = data3$variable)

##########   PCA   ###########################################

cars.pca <- pcomp(~ Infectivity_reduction + Isolation_efficiency + Testing_efficiency, data = data3)
mtcars_pca <- cbind(cbind(data3, cars.pca$scores), car = rownames(data3))

screeplot(cars.pca)
summary(cars.pca)

Loadings <- as.data.frame(cars.pca$loadings[,1:3])
hm <- cbind(car = rownames(Loadings), Loadings)
hmm <- melt(hm, id = c("car"))
ggplot(hmm, aes(variable, car)) + geom_tile(aes(fill = value),
    colour = "white") + scale_fill_gradient(low = "red", high = "green")

plot(cars.pca, which = "correlations")

# plot(cars.pca, which = "scores", cex = 0.8) # Similar to plot(scores(cars.pca)[, 1:3])
ggplot(mtcars_pca, aes(PC1, PC2, label = (mtcars_pca$variable), color = car)) +
      geom_point() + geom_text()

ggplot(mtcars_pca, aes(PC1, PC3, label = (mtcars_pca$variable), color = as.factor(k4$cluster))) +
      geom_point(size = 6) + geom_text(size = 10, vjust = - 1.05)


# mtcars_pca$cluster <- k4$cluster
# partimat(cluster ~ ., data = mtcars_pca[, -4], method = "lda")
linear <- lda(k4$cluster ~ ., mtcars_pca[, c(2:4)])
linear
ggord(linear, as.factor(k4$cluster), ylim = c(-35, 35), xlim = c(-70, 150))


library(scico)
tiff("pca.tiff", width = 30, height = 20, units = "cm", res = 200)
ord <- dudi.pca(mtcars_pca[, c(2:4)], scannf = FALSE, nf = 4)
gr1 <- ggord(ord, as.factor(k4$cluster), 
    cols = scico(4, begin = 0.1, end = 0.75, palette = "batlow"),
    ylim = c(-3, 3), xlim = c(-3, 3.5)) 
gr1
dev.off()


g1 <- ggplot(dd2, aes(x = value, y = dd3$value, 
                  color = as.factor(k4$cluster))) +
    geom_point(size = 4) +
    scale_color_scico_d("Group", begin = 0.1, end = 0.75, palette = "batlow") +
    theme_bw() + theme(text = element_text(size = 20)) +
    geom_text_repel(label = dd2$variable, size = 5) +
    coord_cartesian(xlim = c(0.03, 0.1), ylim = c(0.01, 0.14)) +
    labs(x = "Isolation efficiency", y = "Testing efficiency")
g2 <- ggplot(dd2, aes(x = value, y = dd$value, color = as.factor(k4$cluster))) +
    geom_point(size = 4) +
    scale_color_scico_d("Group", begin = 0.1, end = 0.75, palette = "batlow") +
    theme_bw() + theme(text = element_text(size = 20)) +
    coord_cartesian(xlim = c(0.03, 0.1), ylim = c(0.01, 0.1)) +
    geom_text_repel(label = dd2$variable, size = 5) +
    labs(x = "Isolation efficiency", y = "Infectivity reduction")
g3 <- ggplot(dd3, aes(x = value, y = dd$value, color = as.factor(k4$cluster))) +
    geom_point(size = 4) +
    scale_color_scico_d("Group", begin = 0.1, end = 0.75, palette = "batlow") +
    theme_bw() + theme(text = element_text(size = 20)) +
    coord_cartesian(xlim = c(0.01, 0.15), ylim = c(0.01, 0.1)) +
    geom_text_repel(label = dd2$variable, size = 5) +
    labs(x = "Testing efficiency", y = "Infectivity reduction")

tiff("points.tiff", width = 33, height = 20, units = "cm", res = 300)
ggarrange(g1, g2, g3, nrow = 1, ncol = 3, common.legend = TRUE)
dev.off()

partidata <- mtcars_pca[, c(2:4)]
partidata$cluster <- as.factor(k4$cluster)
partimat(cluster ~ ., data = partidata, method = "lda", col.mean = NA, col.correct=NA, col.wrong=NA)




model <- lm(as.character(cluster) ~ ., data = partidata)
lambda_plot(model)
heli.rsm <- rsm::rsm(as.character(Infectivity_reduction) ~ SO(
                            Isolation_efficiency, Testing_efficiency),
                     data = partidata)
hg1 <- gg_rsm(heli.rsm, form = ~ Isolation_efficiency + Testing_efficiency,
       at = rsm::xs(heli.rsm),
       filled = TRUE )
annotate_figure(hg1,
              left = text_grob("Figure arranged using ggpubr", color = "green", rot = 90),
              right = text_grob(bquote("Superscript: ("*kg~NH[3]~ha^-1~yr^-1*")"), rot = 90),
              fig.lab = "Figure 1", fig.lab.face = "bold")

cc <- as.matrix(xtabs(Infectivity_reduction ~
                Isolation_efficiency + Testing_efficiency, partidata))
contour(cc)

ggplot(faithful, aes(waiting, eruptions)) +
  geom_density_2d()
v <- ggplot(partidata, aes(Isolation_efficiency, Testing_efficiency, z = Infectivity_reduction))
v + geom_contour()
      #  ggplot(partidata, aes(x = Isolation_efficiency, y = Testing_efficiency)) +
      #  geom_point(size = 5)


model <- lm(Infectivity_reduction ~
            (Isolation_efficiency + Testing_efficiency)^2,
            data = partidata)
pareto_plot(model)


dd2$stage <- c(rep(3, 6), 2, 2, 3, 3, 1, 1, 3, 2, 1, 1)
dd3$stage <- c(rep(3, 6), 2, 2, 3, 3, 1, 1, 3, 2, 1, 1)
t1 <- ggplot(dd2, aes(x = value, y = dd3$value,
                  color = as.factor(k4$cluster))) +
    geom_point(size = 4) +
    scale_color_scico_d("Group", begin = 0.1, end = 0.75, palette = "batlow") +
    theme_bw() + theme(text = element_text(size = 20)) +
    geom_text_repel(label = dd2$variable, size = 5) +
    coord_cartesian(xlim = c(0.03, 0.1), ylim = c(0.01, 0.14)) +
    labs(x = "Isolation efficiency", y = "Testing efficiency") + 
    facet_grid(stage ~ .)
t2 <- ggplot(dd2, aes(x = value, y = dd$value, color = as.factor(k4$cluster))) +
    geom_point(size = 4) +
    scale_color_scico_d("Group", begin = 0.1, end = 0.75, palette = "batlow") +
    theme_bw() + theme(text = element_text(size = 20)) +
    coord_cartesian(xlim = c(0.03, 0.1), ylim = c(0.01, 0.1)) +
    geom_text_repel(label = dd2$variable, size = 5) +
    labs(x = "Isolation efficiency", y = "Infectivity reduction") +
    facet_grid(stage ~ .)
t3 <- ggplot(dd3, aes(x = value, y = dd$value, color = as.factor(k4$cluster))) +
    geom_point(size = 4) +
    scale_color_scico_d("Group", begin = 0.1, end = 0.75, palette = "batlow") +
    theme_bw() + theme(text = element_text(size = 20)) +
    coord_cartesian(xlim = c(0.01, 0.15), ylim = c(0.01, 0.1)) +
    geom_text_repel(label = dd2$variable, size = 5) +
    labs(x = "Testing efficiency", y = "Infectivity reduction") +
    facet_grid(stage ~ .)

tiff("points_stage.tiff", width = 33, height = 20, units = "cm", res = 300)
ggarrange(t1, t2, t3, nrow = 1, ncol = 3, common.legend = TRUE)
dev.off()



##########    ALLUVIAL PLOT     ###########################################

# Create a grouped legend
p <- ggplot(newdata, aes(x = Var2, group = Var1, y = value)) +
  geom_col(aes(fill = Var1), position = "fill") #+
  # scale_fill_manual(values = col_define, breaks = c("LFD_daily", "B"), name = "1") +
  # new_scale_fill() +
  # geom_col(aes(fill = Var2)) +
  # scale_fill_manual(values = col_define, breaks = c("C", "D"), name = "2")

ff = dd[-seq(4, nrow(dd), 4), ]
ff2 = dd2[-seq(4, nrow(dd2), 4), ]
ff3 = dd3[-seq(4, nrow(dd3), 4), ]

ff$value <- ff$value / (sum(ff$value))
ff2$value <- ff2$value  / (sum(ff2$value))
ff3$value <- ff3$value  / (sum(ff3$value))

data2 <- rbind(ff2[,-3], ff3[,-3], ff)
data2$Var2 <- c( rep("Isolation efficiency", 12), rep("Testing efficiency", 12), rep("Infectivity reduction", 12))
colnames(data2) <- c("Var1", "value", "Var2")

data2$Var1 <- as.factor(data2$Var1)
data2$Var2 <- as.factor(data2$Var2)


library(pals)
mycolors <- brewer.pal(n = 12, name = "Set3")
p_legend <- cowplot::get_legend(p)
# Alluvial plot without legend
p_alluvial <- ggplot(data2,
                     aes(x = Var2, stratum = Var1, alluvium = Var1,
                        fill = Var1, y = value)) +
  stat_alluvium(aes(fill = Var1), decreasing = TRUE) +
  stat_stratum(geom = "text",
    aes(label = ifelse((Var2) == "Isolation efficiency", as.character(Var1), NA)),
    decreasing = TRUE, size = 5) +
  theme(legend.position = "none", axis.text.x = element_blank(),
  axis.title.x = element_blank(),
  axis.title.y = element_blank(),
  axis.ticks.y = element_blank(),
  text = element_text(size = 20),
  panel.background = element_blank()) +
  scale_fill_manual(values = as.vector(stepped3(12))) +
  coord_flip()
p_alluvial

# Alluvial plot with legend via patchwork
tiff("aiai.tiff", width = 40, height = 35, units = "cm", res = 200)
p_alluvial
dev.off()

