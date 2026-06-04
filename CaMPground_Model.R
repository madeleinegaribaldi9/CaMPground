library(gtools)
library(data.table)
library(dplyr)
setwd("C:/Users/mgaribal/Documents/Madeleine/Camp Model/Permafrost_Module_test/Validation/Sample_Script")
GParameters = read.csv("Model_Parameters.csv",1)
depth = read.csv("Depth_Sample.csv",1)
Annual = read.csv("Annual_Data_Sample.csv",1)
Site_Parameters = merge(Annual,GParameters, by=c("Peatland"))



#Monthly Ground Temperatures from Measured Ground Surface Temperature
#Annual ground surface temperature needs to be in Kelvin
Site_Parameters$STKelvin = Site_Parameters$STmean+273.15

#equation for monthly ground temperature (MTG) at depth
MGT = function(t,k,d,a,z,b,m,p){
  (t*exp(-k*z)) - (a/b * (exp(-z/d))) * sin((pi*m/6)-(z/d)+p)
}
#T is the annual average ground surface temperature in K
#k is the annual temperature decay rate with depth
#z is the depth
#a is the ground surface temperature amplitude (max monthly - min monthly)
#b is the amplitude modifier
#d is the damping depth (decay in amplitude with depth)
#m is the month (1-12)
#p is the period modifier

output5 = NULL
GroundTM = NULL

for (i in 1:length(Site_Parameters$STmean)){
  t = Site_Parameters$STKelvin[i]
  k = Site_Parameters$decay_rate[i]
  d = Site_Parameters$damping_depth[i]
  a = Site_Parameters$Amplitude[i]
  b = Site_Parameters$amp_modifier[i]
  p = Site_Parameters$period[i]
#when I used this for validation, the sites had different number of ground temperature points and depths  
  for (y in 2:ncol(depth)){
      for (l in 1:nrow(depth)){
       if (colnames(depth)[y] == Site_Parameters$Site[[i]]){
        z = depth[l,y]
      } else {
        next
      }
        for (j in 1:12){
          m = j 
        output5$Site = Site_Parameters$Site[[i]]
        output5$Year = Site_Parameters$Year[[i]]
        output5$Month = m
        output5$Depth = z
        output5$GroundT = MGT(t,k,d,a,z,b,m,p)
        output5$GroundT = output5$GroundT - 273.15
        GroundTM = rbind(GroundTM,output5)
      }
    }
  }
}


GroundTM <- as.data.frame(GroundTM)
GroundTM[2:5] = lapply(GroundTM[2:5], as.numeric)
GroundTM$Site = as.character(GroundTM$Site)
GroundTM = na.omit(GroundTM)
write.csv(GroundTM,"Monthly_Ground_Temperature.csv")



