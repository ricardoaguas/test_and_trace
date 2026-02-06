#library(hrbrthemes)
#library(tidyverse)
#library(tidyquant)
#library(ggalt)
#library(ggpattern)
#library(ggpubr)
library(data.table)
library(Hmisc)
library(tibble)
library(purrr)
library(FAdist)
library(plotly)

setwd("C:/test_and_trace")


#########     READ RESULTS    ###################

dd <- read.table("Impact2.txt", header = F, sep = " ")
dd2 <- read.table("Impact_ttr.txt", header = F, sep = " ")

iso <- read.table("isodays.txt", header = F, sep = " ")
iso2 <- read.table("isodays_ttr.txt", header = F, sep = " ")

test_interv <- seq(5,30, by=1)
iso_length <- seq(5,15, by=1)

fig <- plot_ly(x = test_interv,
               y = iso_length,
               z = matrix(dd), 
               type = "contour",
               coloraxis = 'coloraxis'
               )
fig <- fig %>%
  layout(xaxis = list(title = "Testing Interval"),
         font = list(color = "black",size = 14),
          yaxis = list(title = "Isolation Days"))

negtests <- c(1,2)
fig2 <- plot_ly(x = test_interv,
               y = negtests,
               z = matrix(dd2), 
               type = "contour",
               coloraxis = 'coloraxis'
)
fig2 <- fig2 %>%
  layout(xaxis = list(title = "Testing Interval"),
         font = list(color = "black",size = 14),
         yaxis = list(title = "Consecutive negative tests to release"))

m <- list(
  l = 75,
  r = 25,
  b = 25,
  t = 50
  #pad = 4
)
figt <- subplot(fig2, fig, nrows = 2, shareX = TRUE, heights = c(0.2, 0.75)) %>% 
  layout(title = 'Effectiveness of mass testing strategies', coloraxis=list(colorscale='RdBu'),
         autosize = F,
         # width = 1200, height = 800,
         margin = m,
         annotations = list(c(
           list(x = -0.15 , y = 0.375, text = "Isolation Days",
                font = list(color = "black",size = 14),
                textangle = 270,
                showarrow = F, xref='paper', yref='paper', size=48)
         ),
         list(x = -0.15 , y = 0.925, text = "NTTR",
              font = list(color = "black",size = 14),
              textangle = 270,
              showarrow = F, xref='paper', yref='paper', size=48)
         
         )
  )
figt

########################    ITER FIGURE    ################################################################

iter1 <- dd/iso
iter2 <- dd2/iso2

fig3 <- plot_ly(x = test_interv,
               y = iso_length,
               z = matrix(iter1), 
               type = "contour",
               coloraxis = 'coloraxis'
)
fig3 <- fig3 %>%
  layout(xaxis = list(title = "Testing Interval"),
         font = list(color = "black",size = 14),
         yaxis = list(title = "Isolation Days"))

fig4 <- plot_ly(x = test_interv,
                y = negtests,
                z = matrix(iter2), 
                type = "contour",
                coloraxis = 'coloraxis'
)
fig4 <- fig4 %>%
  layout(xaxis = list(title = "Testing Interval"),
         font = list(color = "black",size = 14),
         yaxis = list(title = "Consecutive negative tests to release"))


m <- list(
  l = 50,
  r = 25,
  b = 25,
  t = 50
  #pad = 4
)
figt2 <- subplot(fig4, fig3, nrows = 2, shareX = TRUE, heights = c(0.2, 0.75)) %>% 
  layout(title = 'Incremental Testing Effectiveness Ratio (ITER) ', coloraxis=list(colorscale='Portland'),
         autosize = F,
         # width = 1200, height = 800,
         margin = m,
         annotations = list(c(
           list(x = -0.15 , y = 0.375, text = "Isolation Days",
                font = list(color = "black",size = 14),
                textangle = 270,
                showarrow = F, xref='paper', yref='paper', size=48)
         ),
         list(x = -0.15 , y = 0.925, text = "NTTR",
              font = list(color = "black",size = 14),
              textangle = 270,
              showarrow = F, xref='paper', yref='paper', size=48)
         
         )
  )
figt2


########################    Isolation days FIGURE    ################################################################

fig5 <- plot_ly(x = test_interv,
                y = iso_length,
                z = matrix(iso), 
                type = "contour",
                coloraxis = 'coloraxis'
)
fig5 <- fig5 %>%
  layout(xaxis = list(title = "Testing Interval"),
         font = list(color = "black",size = 14),
         yaxis = list(title = "Isolation Days"))

fig6 <- plot_ly(x = test_interv,
                y = negtests,
                z = matrix(iso2), 
                type = "contour",
                coloraxis = 'coloraxis'
)
fig6 <- fig6 %>%
  layout(xaxis = list(title = "Testing Interval"),
         font = list(color = "black",size = 14),
         yaxis = list(title = "Consecutive negative tests to release"))


m <- list(
  l = 75,
  r = 25,
  b = 50,
  t = 50
  #pad = 4
)
figt3 <- subplot(fig6, fig5, nrows = 2, shareX = TRUE, heights = c(0.2, 0.75)) %>% 
  layout(title = 'Isolation days per person per month', coloraxis=list(colorscale='Cividis'),
         autosize = F,
         # width = 1200, height = 800,
         margin = m,
         annotations = list(c(
           list(x = -0.15 , y = 0.375, text = "Isolation Days",
                font = list(color = "black",size = 14),
                textangle = 270,
                showarrow = F, xref='paper', yref='paper', size=48)
         ),
         list(x = -0.15 , y = 0.925, text = "NTTR",
              font = list(color = "black",size = 14),
              textangle = 270,
              showarrow = F, xref='paper', yref='paper', size=48)
         
         )
  )
figt3



