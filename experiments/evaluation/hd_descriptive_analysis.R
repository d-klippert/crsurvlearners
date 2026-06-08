# Hodgekins
library(riskRegression)
# Load dplyr package
library(dplyr)

library(randomForestSRC)

data(hd)

table(hd$status)/865

head(hd)
sum(is.na(hd))


table(hd$trtgiven, hd$status)


subgroup = hd[hd$age <= 50,]
hist(subgroup$age + subgroup$time)


hist(subgroup$time[subgroup$clinstg==1])


subgroup = hd

subgroup <- subgroup %>%
  mutate(trtgiven_numeric = as.numeric(trtgiven) - 1)

subgroup <- subgroup %>%
  rename(event = status)

subgroup$trtgiven_numeric # RT = 1, CMT = 0
subgroup$trtgiven

subgroup$clinstg <- factor(subgroup$clinstg)

# create dummies for sex: F=0, M=1
#subgroup <- subgroup %>%
 # mutate(sex = ifelse(sex == "F", 0, 1))

# create dummies for medwidsi:
# medwidsi_L = 1 if L and 0 else:
#subgroup <- subgroup %>%
 # mutate(medwidsi_L=ifelse(medwidsi=="L",1,0), medwidsi_N=ifelse(medwidsi=="N",1,0))

DB_T1 = subgroup[subgroup$trtgiven_numeric == 1,]
DB_T1 = DB_T1[,c("time","event","age", "sex", "medwidsi", "extranod","clinstg")]

DB_T0 = subgroup[subgroup$trtgiven_numeric == 0,]
DB_T0 = DB_T0[,c(1,2,4:9)]



table(subgroup$sex, subgroup$trtgiven)
table(subgroup$sex, subgroup$trtgiven)/616
table(subgroup$sex, subgroup$trtgiven)/249

table(subgroup$clinstg, subgroup$trtgiven)
table(subgroup$clinstg, subgroup$trtgiven)/616
table(subgroup$clinstg, subgroup$trtgiven)/249

table(subgroup$medwidsi, subgroup$trtgiven)
table(subgroup$medwidsi, subgroup$trtgiven)/616
table(subgroup$medwidsi, subgroup$trtgiven)/249

table(subgroup$extranod, subgroup$trtgiven)
table(subgroup$extranod, subgroup$trtgiven)/616
table(subgroup$extranod, subgroup$trtgiven)/249

table(subgroup$event, subgroup$trtgiven)
table(subgroup$event, subgroup$trtgiven)/616
table(subgroup$event, subgroup$trtgiven)/249

mean(subgroup$age[subgroup$trtgiven=="RT"])
sd(subgroup$age[subgroup$trtgiven=="RT"])

mean(subgroup$age[subgroup$trtgiven=="CMT"])
sd(subgroup$age[subgroup$trtgiven=="CMT"])

mean(subgroup$time[subgroup$trtgiven=="RT"])
sd(subgroup$time[subgroup$trtgiven=="RT"])

mean(subgroup$time[subgroup$trtgiven=="CMT"])
sd(subgroup$time[subgroup$trtgiven=="CMT"])














