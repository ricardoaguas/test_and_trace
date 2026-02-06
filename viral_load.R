library(hrbrthemes)
library(tidyverse)
library(tidyquant)
library(ggalt)
library(ggpattern)
library(ggplot2)
library(ggpubr)
library(wesanderson)
library(jcolors)
library(data.table)
library(extrafont)
library(Hmisc)
loadfonts(device = "win")

setwd("C:/test_and_trace")

jj<-c(jcolors('pal2'),jcolors('pal4'))
pal1 <- wes_palette("Zissou1", 5, type = "continuous")
pal2 <- wes_palette("Chevalier1", 5, type = "continuous")
pal3 <- wes_palette("Royal1", 5, type = "continuous")
pal4 <- wes_palette("Cavalcanti1", 5, type = "continuous")
pal5 <- wes_palette("Darjeeling1", 5, type = "continuous")

yellow<-"#EFC13A"
teal<-"#00897B"
grass<-"#7CB342"
purple<-"#9c92c2"
orange<-"#D27F3C"
shadowgreen<-"#92c2c2"
bloodred<-pal4[5]
mycols<-c(purple, shadowgreen, grass, teal, yellow, orange)
colours <- c("Absolute viral count" = bloodred, "v1, alpha=50" = yellow, "Viable viral count" = yellow)

# Log_10 of Viral load as function of time
# Considering a (extra) linear increase for the decay rate r -> r(t) = r*(alpha*t)/(alpha+tmax)
LogV <- function(t, tmax = 4.2, Vmax=10^8.2, r=0.17, alpha=1000) {
  if (t <= tmax) {LogV <- log10(Vmax)*(t/tmax)}
  if (t > tmax)  {LogV <- log10(Vmax) + (r*((alpha+t)/(alpha+tmax))*(tmax - t))}
  return(LogV)
}

# Relationship between Culture Prob and Viral load
# my first version for a sigmoidal relationship
CP_v1 <- function(t, tmax = 4.2, Vmax=10^8.2, r=0.17, alpha=1000, beta=0.7, nu=0.07, K=1, A=0, Q=8) {
  Log10V <- LogV(t,tmax = tmax, Vmax=Vmax, r=r, alpha=alpha)
  CP <- A + (K - A)*(1 + Q*exp(-beta*Log10V))^(-1/nu)
  return(CP)
}
# Ricardo's version of a sigmoidal relationship
CP_v2 <-function(t, tmax = 4.2, Vmax=10^8.2, r=0.17, alpha=1000, p1 = 0.00, p2 = 0.958, p3 = 7.12, p4 = 0.85) {
  Log10V <- LogV(t,tmax = tmax, Vmax=Vmax, r=r, alpha=alpha)
  CP <- p1+(p2-p1)/(1+5^((p3-Log10V)*p4))
  return(CP)
}

p1 = 0.00, p2 = 0.958, p3 = 7.12, p4 = 0.85
seqv <- seq(1, 12, by = 0.01)
cc <- c()
for (i in 1:length(seqv)){
  cc[i] <- p1+(p2-p1)/(1+5^((p3-seqv[i])*p4))
}
fd <- as.data.frame(cbind(seqv, cc))

gw1 <- ggplot(data=fd) + 
  geom_line(aes(x = seqv, y = cc), col = "black", size = 1.75) +
  labs(x="Log10 of viral load",
       y="Infectivity") +
  scale_x_continuous(limits = c(1, 12), breaks = seq(0, 12, 2)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .2)) +
  theme_minimal(base_size = 20) +
  theme(legend.position = "bottom", 
      legend.text = element_text(size=17.5))



#################
##### PLOTS #####
#################

Log10Vdata <- tibble( x = seq(from=0, to=30, by=0.1),
                  y1 = modify(x,LogV, alpha=1000),
                  y2 = modify(x,LogV, alpha=50)
                )


CPdata <- tibble( x = seq(from=0, to=30, by=0.1),
                  y1 = modify(x,CP_v2, alpha=1000),
                  # y2 = modify(x,CP_v1, alpha=50),
                  y3 = modify(x,CP_v2, alpha=50)
)


g1 <- ggplot(data=Log10Vdata) + 
  geom_path(mapping=aes(x = x, y = y1, colour = "Absolute viral count"), size = 1.2) +
  geom_path(mapping=aes(x = x, y = y2, colour = "Viable viral count"), size = 1.2) +
  # geom_path(mapping=aes(x=x, y=100, colour="v2, alpha=50"), size=1.2) +
  labs(x="Days since exposure",
       y="Log10 of viral load") +
  scale_x_continuous(limits = c(0, 30)) +
  scale_y_continuous(limits = c(0, 9), breaks = seq(0, 9, 2)) +
  scale_color_manual("", values = colours) +
  theme_minimal(base_size = 20) +
  theme(legend.position = "bottom", 
      legend.text = element_text(size=17.5)) +
  geom_hline(yintercept = 4) +
  geom_hline(yintercept = 6) +
  geom_vline(xintercept = 5.2)
#  geom_vline(xintercept = 4.2)


g2 <- ggplot(data=CPdata) +
  geom_path(mapping=aes(x = x, y = y1, colour = "Absolute viral count"), size = 1.2) +
  # geom_path(mapping=aes(x=x, y=y2, colour="v1, alpha=50"), size=1.2) +
  geom_path(mapping=aes(x=x, y=y3, colour = "Viable viral count"), size = 1.2) +
  labs(x = "Days since exposure",
       y = "Culture probability", size = 16) +
  scale_x_continuous(limits = c(0, 30)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  scale_color_manual("", values = colours) +
  theme_minimal(base_size = 20) +
  theme(legend.position = "bottom", 
      legend.text = element_text(size = 19.5)) +
 # geom_hline(yintercept = 0) +
 geom_vline(xintercept = 5.2)

tiff("active_virus_correction3.tiff", width = 20, height = 45, units = "cm", res = 200)
gg <- ggarrange(g1, g2, gw1, labels = c("Viral Load", "Infectivity", ""),
    label.x = 0.6, label.y = 0.93, font.label = list(size = 20),
    common.legend = TRUE, ncol = 1, nrow = 3)
gg
dev.off()

CP <- p1+(p2-p1)/(1+5^((p3-Log10V)*p4))

form <- cbind(Log10Vdata,CPdata$y3)
gt <- ggplot(data = form, aes(x = y1, y = CPdata$y3)) + geom_line()

# # Create some plots
# # ::::::::::::::::::::::::::::::::::::::::::::::::::
# # Box plot
# bxp <- ggboxplot(df, x = "dose", y = "len",
#     color = "dose", palette = "jco")
# # Dot plot
# dp <- ggdotplot(df, x = "dose", y = "len",
#     color = "dose", palette = "jco")
# # Density plot
# dens <- ggdensity(df, x = "len", fill = "dose", palette = "jco")

##### VIRAL LOAD BY AGE  ###################
max_age <- 100
agevec <- seq(1,max_age,by=1)
tvec <- seq(from=0, to=30, by=0.1)
tmaxvec <- 4.2
Vmaxvec <- 10^7.2
rvec <- 0.17
alphavec <- 50

p1 = 0.00; p2 = 0.958; p3 = 7.12; p4 = 0.85

LogV_age <- function(t=tvec,tmax=tmaxvec, Vmax=Vmaxvec, r=rvec, alpha=alphavec, age=i ) {
  if (t <= tmax) {LogV <- (log10(Vmax)+0.012*age)*(t/tmax) }
  if (t > tmax)  {LogV <- (log10(Vmax)+0.012*age) + (r*((alpha+t)/(alpha+tmax))*(tmax - t))}
  return(LogV)
}

res<-c(0,0,0,0)
for (i in 1:max_age) {
  Log10Vdata <- tibble( x = seq(from=0, to=30, by=0.1),
                        y1 = modify(x,LogV_age, alpha=100)
  )
  CP <- p1+(p2-p1)/(1+5^((p3-Log10Vdata$y1)*p4))
  
  res<-rbind(res,cbind(tvec,rep(i,length(tvec)),Log10Vdata$y1,CP))
}
res<-as.data.frame(res)
colnames(res)<-c("Time","Age","ViralLoad","Infectivity")



g3<-ggplot(res,aes(x=Time,y=ViralLoad,group=Age,colour=Age))
g3<-g3+geom_line(alpha=0.7, size = 1.35)+scale_color_continuous(type = "viridis")+
  labs(x="Days since exposure",
       y="Log10 of viral load") +
  scale_x_continuous(limits=c(0,30)) +
  scale_y_continuous(limits=c(0,9), breaks=seq(0,9,2)) +
  theme_minimal(base_size = 20)+ 
  theme(legend.position="bottom", legend.text=element_text(size=13.5))

g4<-ggplot(res,aes(x=Time,y=Infectivity,group=Age,colour=Age))
g4<-g4+geom_line(alpha=0.7, size = 1.35)+scale_color_continuous(type = "viridis")+
  labs(x="Days since exposure",
       y="Culture probability") +
  scale_x_continuous(limits=c(0, 30)) +
  scale_y_continuous(limits=c(0, 1), breaks=seq(0, 1, 0.2)) +
  theme_minimal(base_size = 20) + 
  theme(legend.position="bottom", legend.text=element_text(size=13.5))

tiff("viral_timeline_age2.tiff", width = 30, height = 25, units = 'cm', res = 300)
ggage<-ggarrange(g3, g4,labels = c("Viral Load", "Infectivity"), font.label = list(size = 20),
            label.x = 0.6, label.y = 0.93, common.legend = TRUE, ncol = 2, nrow = 1)
ggage
dev.off()


########   INDIVIDUAL VARIANCE   ######################
slope_up_mean<-2
slope_up_sd<-0.35
hist(rnorm(50000, slope_up_mean, slope_up_sd))

slope_down_mean <- 0.17
slope_down_sd <- (0.002)
hist(rnorm(5000, slope_down_mean, slope_down_sd))

days_peak_mean<- 4.2
days_peak_sd <- (0.113)
hist(rnorm(5000, days_peak_mean, days_peak_sd))

peak_mean<- 7.2
peak_sd<- 0.151
hist(rnorm(5000, peak_mean, peak_sd))

days_symptoms_shape<-5.81
days_symptoms_scale<-0.95
hist(rgamma(5000, shape = days_symptoms_shape, scale=days_symptoms_scale), xlab = "Days from infection", main = "Symptom day start")

ds<-rgamma(5000, shape = days_symptoms_shape, scale=days_symptoms_scale)
dp<-rnorm(5000, days_peak_mean, days_peak_sd)
diff_peak_symptoms<-dp-ds   ## >1 == peak viral load happens after symptom onset
hist(diff_peak_symptoms)
sum(diff_peak_symptoms<1)/5000 


############      Generate clinical outcomes based on age         ###########################################    

agev<- read.table("age_severity_prob.txt", header = T)

tmaxvec <- 4.2     ## time to peak
Vmaxvec <- 10^7.2  ## max viral load
rvec <- 0.17       ## down slope
alphavec <- 50     ## down slope time penalty

findagegroup<-function(age){
  ww<-which(between(age, agev[, 1], agev[, 2]))
  return(ww)
}
roundagegroup<-function(age){
  if(age<16){ww<-age}
  else{ww<-16}
  return(ww)
}
yearlyage<-function(age){
  ageyear<-sample(seq(agev[age, 1], agev[age, 2],by=1),1)
  return(ageyear)
}

pop<-10000
## import age structure
popstruc <- read.csv("pop_structure_X.csv", header = T)
# convert from 1000s to total numbers
popstruc[, 2] <- popstruc[, 2] * 1000
popstruc2<-popstruc[1:5,]
popstruc2[6,]<-popstruc[6,]+popstruc[7,]
popstruc2[7,]<-popstruc[8,]+popstruc[9,]
popstruc2[8,]<-popstruc[10,]+popstruc[11,]
popstruc2[9,]<-popstruc[12,]+popstruc[13,]
popstruc2[10,]<-popstruc[14,]+popstruc[15,]+popstruc[16,]+popstruc[17,]+
                popstruc[18,]+popstruc[19,]+popstruc[20,]+popstruc[21,]
popstruc2$agefloor<-seq( 1, 10, by = 1)


## assign an age group to each individual
##   ==> this assumes prevalence is identical in each age group
##       for more realism use prevalence by age group instead of age structure
samplesize <- (pop)
ages <- with(popstruc2, sample(length(popstruc2[, 1]),
                samplesize, p = (popstruc2[, 2] / sum(popstruc2[, 2])), replace = T)) 
# get the corresponding ages
bb<-sapply(ages, yearlyage)


# prob of each outcome
outcomeprob <- cbind( group = seq( 1, 10, by = 1), agev[, -c(1, 2)])
outcomenumbers <- matrix(0, nrow = length( outcomeprob$group), ncol = 100)
for (i in 1:length(outcomeprob$group)){
  outcomenumbers[i,] <- sample(c("Other", "PAMS", "Hospitalised"), size = 100, replace = TRUE, prob = outcomeprob[i,-1])
}

outcomebyage <- function(agegroup){
  r <- sample(outcomenumbers[agegroup,],1)
  return(r)
}

outs <- sapply(ages, outcomebyage)


############   GET VIRAL LOAD PROFILE BASED ON AGE AND OUTCOME    ############################

LogV_age_out <- function(t=tvec, tmax=tmaxvec, Vmax=Vmaxvec, r=rvec, alpha=alphavec, age=i, outcome=j ) {
  if (outcome == "Other"){scale_out <- 0.35}
  else if (outcome == "Hospitalised") {scale_out <- 1.0}
  else if (outcome == "PAMS") {scale_out <- -0.25}
  # print(scale_out)
  if (t <= tmax) {LogV <- (log10(Vmax)+0.012*age+scale_out) * (t/tmax) }
  if (t > tmax)  {LogV <- (log10(Vmax)+0.012*age+scale_out) + (r*((alpha+t)/(alpha+tmax))*(tmax - t))}
  return(LogV)
}

res2<-c(0,0,0,0,0,0)
for (i in 1:pop) {
  outs<-sapply(ages[i], outcomebyage)
  Log10Vdata <- tibble( x = seq(from=0, to=30, by=0.1),
            y1 = modify(x,LogV_age_out, alpha=100, age = bb[i], outcome = outs)
  )
  CP <- p1+(p2-p1)/(1+5^((p3-Log10Vdata$y1)*p4))
  
  res2<-rbind(res2,cbind(tvec,rep(i,length(tvec)),rep(ages[i],length(tvec)), rep(outs,length(tvec)),Log10Vdata$y1,CP))
}
res2<-res2[-1,]
res2<-as.data.frame(res2)
rownames(res2)<-NULL
res2[,1]<-as.numeric(res2[,1])
res2[,2]<-as.numeric(res2[,2])
res2[,3]<-as.numeric(res2[,3])
res2[,5]<-as.numeric(res2[,5])
res2[,6]<-as.numeric(res2[,6])
colnames(res2)<-c("Time","Individual","Age","Outcome","ViralLoad","Infectivity")
res2$Outcome<-as.factor(res2$Outcome)

tiff("age_outcomes.tiff", width = 35, height = 20, units = "cm", res = 300)
ggplot(data.frame(res2), aes(x = Outcome, fill = Outcome)) +
  geom_bar() +
  scale_fill_manual(values = c("blue", "black", "red"))+
  facet_wrap(~ Age, ncol = 5) +
  theme_bw(base_size = 16) +
  theme(strip.background = element_rect(fill = "black")) +
  theme(strip.text = element_text(colour = "white")) +
  theme(legend.position = "top")
dev.off()

g6<-ggplot(res2,aes(x=Time,y=ViralLoad,group=Individual,colour=Outcome))
g6<-g6+geom_line(alpha=0.7, size = 1.35) +
  scale_fill_manual(values = c("blue", "black", "red"))+
  scale_colour_manual(values = c("blue", "black", "red"))+
  labs(x="Days since exposure",
       y="Log10 of viral load") +
  scale_x_continuous(limits=c(0,30), expand = c(0,0)) +
  scale_y_continuous(limits=c(0,10), breaks=seq(2,12,2)) +
  theme_minimal(base_size = 20)+ 
  theme(legend.position="bottom", legend.text=element_text(size=17.5))
# g6
g7<-ggplot(res2,aes(x=Time,y=Infectivity,group=Individual,colour=Outcome))
g7<-g7+geom_line(alpha=0.7, size = 1.35) +
  scale_colour_manual(values = c("blue", "black", "red"))+
  labs(x="Days since exposure",
       y="Culture Probability") +
  scale_x_continuous(limits=c(0, 30),expand = c(0, 0)) +
  scale_y_continuous(limits=c(0, 1), breaks=seq(.2, 1, .2),expand = c(0, 0)) +
  theme_minimal(base_size = 20)+ 
  theme(legend.position="bottom", legend.text=element_text(size=17.5))
# g7
tiff("viral_timeline_age_outcome.tiff", width = 30, height = 18, units = 'cm', res = 200)
ggageout<-ggarrange(g6, g7,labels = c("Viral Load", "Infectivity"), font.label = list(size = 20),
    label.x = 0.6, label.y = 0.93, common.legend = TRUE, ncol = 2, nrow = 1)
ggageout
dev.off()

tiff("fig1.tiff", width = 30, height = 35, units = 'cm', res = 200)
fig1<-ggarrange(ggageout, ggage, labels = c("A", "B"), font.label = list(size = 20),
        common.legend = FALSE, ncol = 1, nrow = 2)
fig1
dev.off()

######    INTRODUCE INDIVIDUAL VARIATION  #######################

res3<-c(0,0,0,0,0,0)
for (i in 1:pop) {
  outs<-sapply(ages[i], outcomebyage)
  Log10Vdata <- tibble( x = seq(from=0, to=30, by=0.1),
                        y1 = modify(x,LogV_age_out, tmax = rnorm(1, days_peak_mean, days_peak_sd), 
                                    Vmax = 10^(rnorm(1, peak_mean, peak_sd)), r = rnorm(1, slope_down_mean, slope_down_sd),
                                    alpha=100, age = bb[i], outcome = outs)
  )
  CP <- p1+(p2-p1)/(1+5^((p3-Log10Vdata$y1)*p4))
  
  res3<-rbind(res3,cbind(tvec,rep(i,length(tvec)),rep(ages[i],length(tvec)), rep(outs,length(tvec)),Log10Vdata$y1,CP))
}
res3<-res3[-1,]
res3<-as.data.frame(res3)
rownames(res3)<-NULL
res3[,1]<-as.numeric(res3[,1])
res3[,2]<-as.numeric(res3[,2])
res3[,3]<-as.numeric(res3[,3])
res3[,5]<-as.numeric(res3[,5])
res3[,6]<-as.numeric(res3[,6])
colnames(res3)<-c("Time","Individual","Age","Outcome","ViralLoad","Infectivity")
res3$Outcome<-as.factor(res3$Outcome)

ggplot(data.frame(res3), aes(x=Outcome)) +
  geom_bar()+facet_wrap(~Age)


g8<-ggplot(res3,aes(x=Time,y=ViralLoad,group=Individual,colour=Outcome))
g8<-g8+geom_line(alpha=0.7)+
  scale_fill_manual(values = c("blue", "black", "red"))+
  scale_colour_manual(values = c("blue", "black", "red"))+
  labs(x="Days since exposure",
       y="Log10 of viral load") +
  scale_x_continuous(limits=c(0,30), expand = c(0,0)) +
  scale_y_continuous(limits=c(0,10), breaks=seq(2,12,2)) +
  theme_minimal(base_size = 12)+ 
  theme(legend.position="bottom", legend.text=element_text(size=12.5))

g9<-ggplot(res3,aes(x=Time,y=Infectivity,group=Individual,colour=Outcome))
g9<-g9+geom_line(alpha=0.7)+
  scale_colour_manual(values = c("blue", "black", "red"))+
  labs(x="Days since exposure",
       y="Culture probability") +
  scale_x_continuous(limits=c(0,30),expand = c(0, 0)) +
  scale_y_continuous(limits=c(0,1), breaks=seq(.2,1,.2),expand = c(0, 0)) +
  theme_minimal(base_size = 12)+ 
  theme(legend.position="bottom", legend.text=element_text(size=12.5))

tiff("viral_timeline_age_outcome_var.tiff", width = 30, height = 25, units = 'cm', res = 300)
ggage<-ggarrange(g8, g9,labels = c("Viral Load", "Infectivity"), label.x = 0.7, label.y = 0.93, common.legend = TRUE, ncol = 2, nrow = 1)
ggage
dev.off()


#########      Example individual     ################################################################### 
pp <- which(res3$Individual == 60)
indtoplot <- res3[pp,]
library(ggrepel)
dd2<-subset(indtoplot, Time >= 7)
dd<-subset(indtoplot, ViralLoad >6 & Time < 7)

zz2 <- round((sum(dd$ViralLoad))/sum(indtoplot$ViralLoad), 3)
zz <- round(sum(dd2$ViralLoad)/sum(indtoplot$ViralLoad),3) - zz2

# tiff("viral_load_timeline_pp.tiff", width = 30, height = 25, units = 'cm', res = 300)
p1 <- ggplot(indtoplot, aes(x=Time, y=ViralLoad)) + geom_line()+ theme_classic()+
  geom_ribbon(data=subset(indtoplot, Time>=7),
              aes(x=Time,ymax=ViralLoad),ymin=0,fill="#3557af", alpha=0.5)+
  geom_ribbon(data=subset(indtoplot, ViralLoad>6 & Time<7),
              aes(x=Time,ymax=ViralLoad),ymin=0,fill="seagreen", alpha=0.5)+
  geom_label( label= zz,
              x=4.1, y=0.1,
              label.padding = unit(0.55, "lines"), # Rectangle size around label
              label.size = 0.35,
              color = "black",
              fill="white" )+
  geom_label( label= zz2,
              x=9.1, y=0.1,
              label.padding = unit(0.55, "lines"), # Rectangle size around label
              label.size = 0.35,
              color = "black",
              fill="white" )+
  geom_label_repel(data = indtoplot[which(indtoplot$Time==0),], 
                   label = 'Infection', box.padding = 0.2,
                   point.padding = 0.2,
                   nudge_x = 0.15,
                   nudge_y = .05,
                   segment.curvature = -1e-20)+
  geom_label_repel(data = indtoplot[which(indtoplot$Time==5),], 
                   label = 'Mean Symptom start day', box.padding = 0.25,
                   point.padding = 0.2, 
                   nudge_x = 0.15,
                   nudge_y = .05,
                   segment.curvature = -1e-20)+
  geom_label_repel(data = indtoplot[which(indtoplot$Time==7),], 
                   label = 'Mean Test Day',min.segment.length = 0, box.padding = 0.25,
                   point.padding = 0.2, 
                   nudge_x = 0.15,
                   nudge_y = .05,
                   segment.curvature = -1e-20)+
  # scale_y_continuous(limits=c(0,0.9), breaks=seq(.2,1,.2),expand = c(0, 0))+
  # geom_hline(yintercept=0.2, linetype='dotted', col = 'grey80', size=2)+
  geom_label(label="First day LFD LOD is reached", 
              x=3.1, y=6,
              label.padding = unit(0.55, "lines"), # Rectangle size around label
              label.size = 0.35,
              color = "black",
              fill="white" )
p1
# dev.off()


### hospitalised person
oo <- which(res3$Outcome == "Hospitalised")
pers <- res3$Individual[oo[1]]
pp <- which(res3$Individual == pers)
indtoplot <- res3[pp,]
library(ggrepel)
dd2<-subset(indtoplot, Time >= 7)
dd<-subset(indtoplot, ViralLoad >6 & Time < 7)
zz2 <- round((sum(dd$Infectivity))/sum(indtoplot$Infectivity), 3)
zz <- round(sum(dd2$Infectivity)/sum(indtoplot$Infectivity), 3)
totinf_hosp <- sum(indtoplot$Infectivity)
inf_hosp_test <- sum(dd$Infectivity)
inf_hosp_sym <- sum(dd2$Infectivity)
length_hosp <- length(unique(res3$Individual[oo]))


# tiff("viral_infec_timeline_pp.tiff", width = 30, height = 25, units = 'cm', res = 300)
p1 <- ggplot(indtoplot, aes(x=Time, y=Infectivity)) + geom_line()+ theme_classic(base_size = 16)+
  geom_ribbon(data=subset(indtoplot, Time>=7),
              aes(x=Time,ymax=Infectivity),ymin=0,fill="#3557af", alpha=0.5)+
  geom_ribbon(data=subset(indtoplot, ViralLoad>6 & Time < 7),
              aes(x=Time,ymax=Infectivity),ymin=0,fill="seagreen", alpha=0.5)+
  geom_label(label = zz2,
              aes(size = 25),
              x=4.5, y=0.1,
              label.padding = unit(0.55, "lines"), # Rectangle size around label
              label.size = 0.5,
              color = "black",
              fill="white" )+
  geom_label(label= zz,
              aes(size = 25),
              x=9.5, y=0.1,
              label.padding = unit(0.55, "lines"), # Rectangle size around label
              label.size = 0.5,
              color = "black",
              fill="white" )+
  geom_label_repel(data = indtoplot[which(indtoplot$Time==0),],
                   label = 'Infection', box.padding = 0.2,
                   point.padding = 0.2,
                   nudge_x = 0.15,
                   nudge_y = .05,
                   segment.curvature = -1e-20)+
  geom_label_repel(data = indtoplot[which(indtoplot$Time==5),], 
                   label = 'Mean symptom start day', box.padding = 0.25,
                   point.padding = 0.2,
                   nudge_x = 0.15,
                   nudge_y = .05,
                   segment.curvature = -1e-20)+
  geom_label_repel(data = indtoplot[which(indtoplot$Time==7),], 
                   label = 'Mean test day following symptom onset',min.segment.length = 0, box.padding = 0.25,
                   point.padding = 0.2,
                   nudge_x = 1.5,
                   nudge_y = .015,
                   segment.curvature = -1e-20)+
  scale_y_continuous(limits=c(0,0.99), breaks=seq(.2,1,.2),expand = c(0, 0))+
  # geom_hline(yintercept=0.2, linetype='dotted', col = 'grey80', size=2)+
  geom_label(label="First day LFD LOD is reached", 
              x=3.1, y=.2,
              label.padding = unit(0.55, "lines"), # Rectangle size around label
              label.size = 0.35,
              color = "black",
              fill="white" ) + theme(legend.position = "none")
p1
# dev.off()



### other
oo <- which(res3$Outcome == "Other")
pers <- res3$Individual[oo[1]]
pp <- which(res3$Individual == pers)
indtoplot <- res3[pp,]
dd2<-subset(indtoplot, Time >= 7)
dd<-subset(indtoplot, ViralLoad >6 & Time < 7)
zz2 <- round((sum(dd$Infectivity))/sum(indtoplot$Infectivity), 3)
zz <- round(sum(dd2$Infectivity)/sum(indtoplot$Infectivity), 3)
totinf_other <- sum(indtoplot$Infectivity)
inf_other_test <- sum(dd$Infectivity)
inf_other_sym <- sum(dd2$Infectivity)
length_other <- length(unique(res3$Individual[oo]))

# tiff("viral_infec_timeline_pp.tiff", width = 30, height = 25, units = 'cm', res = 300)
p2 <- ggplot(indtoplot, aes(x=Time, y=Infectivity)) + geom_line()+ theme_classic(base_size = 16)+
  geom_ribbon(data=subset(indtoplot, Time>=7),
              aes(x=Time,ymax=Infectivity),ymin=0,fill="#3557af", alpha=0.5)+
  geom_ribbon(data=subset(indtoplot, ViralLoad>6 & Time < 7),
              aes(x=Time,ymax=Infectivity),ymin=0,fill="seagreen", alpha=0.5)+
  geom_label(label = zz2, aes(size = 25),
              x=4.5, y=0.1,
              label.padding = unit(0.55, "lines"), # Rectangle size around label
              label.size = 0.35,
              color = "black",
              fill="white" )+
  geom_label(label= zz, aes(size = 25), 
              x=9.5, y=0.1,
              label.padding = unit(0.55, "lines"), # Rectangle size around label
              label.size = 0.35,
              color = "black",
              fill="white" )+
  geom_label_repel(data = indtoplot[which(indtoplot$Time==0),], 
                   label = 'Infection', box.padding = 0.2,
                   point.padding = 0.2,
                   nudge_x = 0.15,
                   nudge_y = .05,
                   segment.curvature = -1e-20)+
  geom_label_repel(data = indtoplot[which(indtoplot$Time==5),], 
                   label = 'Mean symptom start day', box.padding = 0.25,
                   point.padding = 0.2,
                   nudge_x = 0.15,
                   nudge_y = .05,
                   segment.curvature = -1e-20)+
  geom_label_repel(data = indtoplot[which(indtoplot$Time==7),], 
                   label = 'Mean test day following symptom onset',min.segment.length = 0, box.padding = 0.25,
                   point.padding = 0.2,
                   nudge_x = 0.15,
                   nudge_y = .05,
                   segment.curvature = -1e-20)+
  scale_y_continuous(limits=c(0,0.9), breaks=seq(.2,1,.2),expand = c(0, 0))+
  # geom_hline(yintercept=0.2, linetype='dotted', col = 'grey80', size=2)+
  geom_label(label="First day LFD LOD is reached", 
              x=3.1, y=.2,
              label.padding = unit(0.55, "lines"), # Rectangle size around label
              label.size = 0.35,
              color = "black",
              fill="white" ) + theme(legend.position = "none")
p2

####  PAMS
oo <- which(res3$Outcome == "PAMS")
pers <- res3$Individual[oo[1]]
pp <- which(res3$Individual == pers)
indtoplot <- res3[pp,]
library(ggrepel)
dd2<-subset(indtoplot, Time >= 7)
dd<-subset(indtoplot, Time > 3.7)
zz2 <- round((sum(dd$Infectivity))/sum(indtoplot$Infectivity), 3)
zz <- round(sum(dd2$Infectivity)/sum(indtoplot$Infectivity), 3)
totinf_pams <- sum(indtoplot$Infectivity)
inf_pams_test <- sum(dd$Infectivity)
length_pams <- length(unique(res3$Individual[oo]))
inf_pams_sym <- 0.00001

# tiff("viral_infec_timeline_pp.tiff", width = 30, height = 25, units = 'cm', res = 300)
p3 <- ggplot(indtoplot, aes(x=Time, y=Infectivity)) + geom_line()+ theme_classic(base_size = 16)+
  # geom_ribbon(data=subset(indtoplot, Time>=7),
  #             aes(x=Time,ymax=Infectivity),ymin=0,fill="#3557af", alpha=0.5)+
  geom_ribbon(data=subset(indtoplot, Time > 3.7 ),
              aes(x=Time,ymax=Infectivity),ymin=0,fill="seagreen", alpha=0.5)+
  geom_label(label = zz2, aes(size = 25),
              x=4.5, y=0.1,
              label.padding = unit(0.55, "lines"), # Rectangle size around label
              label.size = 0.35,
              color = "black",
              fill="white" )+
  geom_label_repel(data = indtoplot[which(indtoplot$Time==0),], 
                   label = 'Infection', box.padding = 0.2,
                   point.padding = 0.2,
                   nudge_x = 0.15,
                   nudge_y = .05,
                   segment.curvature = -1e-20)+
  scale_y_continuous(limits=c(0,0.9), breaks=seq(.2,1,.2),expand = c(0, 0))+
  geom_label(label="First day LFD LOD is reached",
              x=3.1, y=.2,
              label.padding = unit(0.55, "lines"), # Rectangle size around label
              label.size = 0.35,
              color = "black",
              fill="white" ) + theme(legend.position = "none")
p3

i1 <- inf_pams_test/(inf_pams_test+inf_other_test+inf_hosp_test)
i2 <- inf_other_test/(inf_pams_test+inf_other_test+inf_hosp_test)
i3 <- inf_hosp_test/(inf_pams_test+inf_other_test+inf_hosp_test)

i4 <- inf_pams_sym/(inf_hosp_sym+inf_other_sym+inf_pams_sym)
i5 <- inf_other_sym/(inf_hosp_sym+inf_other_sym+inf_pams_sym)
i6 <- inf_hosp_sym/(inf_hosp_sym+inf_other_sym+inf_pams_sym)

i7 <- totinf_pams/(totinf_hosp+totinf_other+totinf_pams)
i8 <- totinf_other/(totinf_hosp+totinf_other+totinf_pams)
i9 <- totinf_hosp/(totinf_hosp+totinf_other+totinf_pams)

datatest <- as.data.frame(rbind(cbind (c(i1,i2,i3), c("PAMS", "Other", "Hospitalisation"),rep("Mass Testing", 3)),
          cbind (c(i4,i5,i6), c("PAMS", "Other", "Hospitalisation"), rep("Symptomatic Testing", 3)),
          cbind (c(i7,i8,i9), c("PAMS", "Other", "Hospitalisation"), rep("Total Infectivity", 3))))
colnames(datatest) <- c("Relative_Contribution", "Outcome", "Group")
datatest$Group <- as.factor(datatest$Group)
datatest$Group <- factor(datatest$Group, levels = c("Mass Testing",  "Total Infectivity","Symptomatic Testing", ordered = TRUE))
datatest$Outcome <- as.factor(datatest$Outcome)
datatest$Relative_Contribution <- as.numeric(datatest$Relative_Contribution)

p4 <- ggplot(datatest, aes(x = Outcome, y = Relative_Contribution, fill = Group)) +
    geom_bar(stat = "identity", position = position_dodge()) +
    scale_fill_brewer(palette = "Set2") +
    theme_classic(base_size = 16) +
    scale_y_continuous(limits=c(0,0.8), breaks=seq(0,1,.2),expand = c(0, 0)) +
    labs(x = "",
        y = "Relative contribution to preventable infectivity") +
    theme(legend.position=c(0.8, 0.8), legend.text = element_text(size=16.5), legend.title = element_blank())


tiff("testing_value.tiff", width = 45, height = 40, units = 'cm', res = 200)
ggarrange(p1 , p2 , p3 , p4,
      nrow = 2, ncol = 2, hjust = c(-.75,-1.5,-1.5),  
      labels = c("A", "B", "C", ""), font.label = list(size = 16, face = "bold"))
dev.off()




dd <- subset(indtoplot, ViralLoad>= 7 & Time < 21) 
tiff("viral_iso_timeline_pp.tiff", width = 30, height = 25, units = 'cm', res = 300)
ggplot(indtoplot, aes(x=Time, y=Infectivity)) + geom_line()+ theme_classic()+
  geom_ribbon(data=subset(indtoplot, Time >= 7 & Time < 21),
              aes(x=Time,ymax=Infectivity),ymin=0,fill="seagreen", alpha=0.5)+
  geom_label( label=round((sum(dd$Infectivity))/sum(indtoplot$Infectivity),3), 
              x=7.1, y=0.1,
              label.padding = unit(0.55, "lines"), # Rectangle size around label
              label.size = 0.35,
              color = "black",
              fill="white" )+
  geom_label_repel(data = indtoplot[which(indtoplot$Time==0),], 
                   label = 'Infection', box.padding = 0.2,
                   point.padding = 0.2,
                   nudge_x = 0.15,
                   nudge_y = .05,
                   segment.curvature = -1e-20)+
  geom_label_repel(data = indtoplot[which(indtoplot$Time==7),], 
                   label = 'Test Day',min.segment.length = 0, box.padding = 0.25,
                   point.padding = 0.2, 
                   nudge_x = 0.15,
                   nudge_y = .05,
                   segment.curvature = -1e-20)+
  scale_y_continuous(limits=c(0,0.7), breaks=seq(.2,1,.2),expand = c(0, 0))
dev.off()

dd <- subset(indtoplot, ViralLoad>= 4 & Time < 11) 
tiff("viral_iso2_timeline_pp.tiff", width = 30, height = 25, units = 'cm', res = 300)
ggplot(indtoplot, aes(x=Time, y=Infectivity)) + geom_line()+ theme_classic()+
  geom_ribbon(data=subset(indtoplot, Time >= 4 & Time < 11),
              aes(x=Time,ymax=Infectivity),ymin=0,fill="seagreen", alpha=0.5)+
  geom_label( label=round((sum(dd$Infectivity))/sum(indtoplot$Infectivity),3), 
              x=4.1, y=0.1,
              label.padding = unit(0.55, "lines"), # Rectangle size around label
              label.size = 0.35,
              color = "black",
              fill="white" )+
  geom_label_repel(data = indtoplot[which(indtoplot$Time==0),], 
                   label = 'Infection', box.padding = 0.2,
                   point.padding = 0.2,
                   nudge_x = 0.15,
                   nudge_y = .05,
                   segment.curvature = -1e-20)+
  geom_label_repel(data = indtoplot[which(indtoplot$Time==4),], 
                   label = 'Test Day',min.segment.length = 0, box.padding = 0.25,
                   point.padding = 0.2, 
                   nudge_x = 0.15,
                   nudge_y = .05,
                   segment.curvature = -1e-20)+
  scale_y_continuous(limits=c(0,0.7), breaks=seq(.2,1,.2),expand = c(0, 0))
dev.off()


###########     TIME to Test depending on testing frequency  #################
test_interv <- 30
N <- pop   ### CHANGE THIS
# hist(rpois(N, test_interv))  # day of testing for asymptomatic
test_day <- rpois(N, test_interv)
  
# change thres to symptom date
hist(rgamma3(pop,shape=1,scale=1,thres=10)) # day of testing for symptomatic



res3<-c(0,0,0,0,0,0)
for (i in 1:pop) {
  outs<-sapply(ages[i], outcomebyage)
  Log10Vdata <- tibble( x = seq(from=0, to=30, by=0.1),
                        y1 = modify(x,LogV_age_out, tmax = rnorm(1, days_peak_mean, days_peak_sd), 
                                    Vmax = 10^(rnorm(1, peak_mean, peak_sd)), r = rnorm(1, slope_down_mean, slope_down_sd),
                                    alpha=100, age = bb[i], outcome = outs)
  )
  CP <- p1+(p2-p1)/(1+5^((p3-Log10Vdata$y1)*p4))
  
  res3<-rbind(res3,cbind(tvec,rep(i,length(tvec)),rep(ages[i],length(tvec)), rep(outs,length(tvec)),Log10Vdata$y1,CP))
}
res3<-res3[-1,]
res3<-as.data.frame(res3)
rownames(res3)<-NULL
res3[,1]<-as.numeric(res3[,1])
res3[,2]<-as.numeric(res3[,2])
res3[,3]<-as.numeric(res3[,3])
res3[,5]<-as.numeric(res3[,5])
res3[,6]<-as.numeric(res3[,6])
colnames(res3)<-c("Time","Individual","Age","Outcome","ViralLoad","Infectivity")
res3$Outcome<-as.factor(res3$Outcome)

ggplot(data.frame(res3), aes(x=Outcome)) +
  geom_bar()+facet_wrap(~Age)







