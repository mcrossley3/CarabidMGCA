
setwd ('C:/Users/tmuga/OneDrive/Desktop/School/New updated slug data')

library(lubridate)
library(RColorBrewer)
library(scales)
library(viridis)
library(performance)
library(glmmTMB)
library(sjPlot)
library(ggplot2)

# Theme for sjPlot
theme1 = theme_classic() +
  theme(axis.line = element_line(size=2)) +
  theme(axis.ticks = element_line(size=2)) + 
  theme(axis.ticks.length=unit(.25, "cm")) + 
  theme(axis.text = element_text(colour='black',size=20)) +
  theme(axis.title = element_text(colour='black',size=24)) + 
  theme(plot.margin = margin(t=15,r=5,b=5,l=5, unit="pt")) + 
  theme(legend.position='none') +
  theme(plot.title = element_blank())


#Import data
dat = read.table('./data/carabidgutmodified.txt',sep='\t',header=T)
dat$Date2 = as.Date(dat$Date,format='%m/%d/%Y')
dat$Year = year(dat$Date2)
dat$Beetle.species = trimws(dat$Beetle.species,which='right')


# Number of sites sampled in 2022 and 2023
length(unique(dat$Location[which(dat$Year==2022)])) #7
length(unique(dat$Location[which(dat$Year==2023)])) #13
length(unique(out$Site)) #16


# Avg. detection rates across beetle species
Plus = apply(array(species),1,function(x){sum(out$Slug_positive[which(out$Species==x)])})
N = apply(array(species),1,function(x){sum(out$N[which(out$Species==x)])})
cbind(species,round(100*Plus/N,2),N)
mean(out$Prop.positive)
sum(N)


# Vectors of unique locations, species, dates
locations = sort(unique(dat$Location))
locations.short = c( "Cattail","Emmerson","Frightland","Greensboro","Greensboro dukes rd","Hill","Hillsboro Stubble","Hillsboro Wheat","Isaacson","Kenton","Key Wallace","McCloskey","Melvin","Phillips","Pierson","Templeville") #for barplots later
cbind(locations,locations.short)
species = sort(unique(dat$Beetle.species))
species.short = c('A. punctiforme','A. sericea','C. tricolor','H. affinis','H. rufipes','P. chalcites','P. lucublandus','P. melanarius','S. quadriceps') #for barplots later
cbind(species,species.short)
dates = sort(unique(dat$Date))


# Summarize slug positives across species, sites, and dates
out = data.frame('Species'=NA,'Site'=NA,'Date'=NA,'Slug_positive'=NA,'Slug_negative'=NA)
ox = 1
for (i in 1:length(species)){
  locations2 = unique(dat$Location[which(dat$Beetle.species==species[i])])
  for(j in 1:length(locations2)){
    dates2 = unique(dat$Date[which(dat$Beetle.species==species[i] & dat$Location==locations2[j])])
    for(k in 1:length(dates2)){
      dat2 = dat[which(dat$Beetle.species==species[i] & dat$Location==locations2[j] & dat$Date==dates2[k]),]
      out[ox,1] = species[i]
      out[ox,2] = locations2[j]
      out[ox,3] = dates2[k]
      out[ox,4] = length(which(dat2$COI.gel=='Yes'))
      out[ox,5] = length(which(dat2$COI.gel=='No'))
      ox = ox + 1
    }
  }
}
out$Date2 = as.Date(out$Date,format='%m/%d/%Y')
out$N = out$Slug_positive + out$Slug_negative
out$Prop.positive = out$Slug_positive / out$N
out$Prop.negative = 1 - out$Prop.positive
out$Year = year(out$Date2)
out$Year2 = as.factor(out$Year)
out$Species2 = factor(out$Species, levels=c('Pterostichus melanarius','Agonum punctiforme','Amphasia sericea','Chlaenius tricolor','Harpalus affinis','Harpalus rufipes','Poecilus chalcites','Poecilus lucublandus','Scarites quadriceps'))
out$Species3 = as.factor(out$Species)
out$Site2 = as.factor(out$Site)

# Add covariates to out dataframe
slugs = read.table('./data/slugs_beetles_weather_landscape_traits.txt',sep='\t',header=T)
slugs$Slug.activity.density = slugs$Total.slugs / 3600 #equates to slugs per square cm (4 shingles, each with 900 cm2)
slugs$Ground.cover.or.crop[which(slugs$Ground.cover.or.crop=='Tilled then Soybean')] = 'Tilled then soybean'
slugs$Ground.cover.or.crop[which(slugs$Ground.cover.or.crop=='Weed stubble then Corn')] = 'Weed stubble then corn'
slugs.locations = sort(unique(slugs$Location))
match(locations,slugs.locations) #check that location names match between datasets
guilds = read.table('./data/beetle_feeding_guilds.txt',sep='\t',header=T) #beetle feeding guild classifications
guilds$Feeding_guild = trimws(guilds$Feeding_guild,which='both')
# Convert total carabids to activity density
slugs$Date.x = as.Date(slugs$Date.x)
slugs$Slug.activity.density = slugs$Total.slugs / 3600 #equates to slugs per square cm (4 shingles, each with 900 cm2)
slugs$Interval = NA
sites = unique(slugs$Site.x)
for (s in 1:1:length(sites)){
  years = unique(slugs$Year.x[which(slugs$Site.x==sites[s])])
  for (y in 1:length(years)){
    slugs3 = slugs[which(slugs$Site.x==sites[s] & slugs$Year.x==years[y]),]
    slugs3 = slugs3[order(slugs3$Date.x,decreasing=F),]
    slugs$Interval[which(slugs$Site.x==sites[s] & slugs$Date.x==slugs3$Date.x[1])] = 7 #7 day interval leading up to first sample
    for (i in 2:nrow(slugs3)){
      pos = which(slugs$Site.x==sites[s] & slugs$Date.x==slugs3$Date.x[i]) #position of site s and date i in main slugs dataframe
      slugs$Interval[pos] = slugs3$Date.x[i] - slugs3$Date.x[i-1]
    }
  }
}
slugs$Carabid.activity.density = slugs$Total.carabids / slugs$Interval


out$Slug.activity.density = out$Interval = out$Carabid.activity.density = out$GDD.SampleDays = out$Rain.SampleDays = out$p.soy = out$p.corn = out$p.seminatural = out$Ground.cover.or.crop = out$Feeding.guild = NA
nomatch = c()
for (i in 1:nrow(out)){
  pos = which(slugs$Location==out$Site[i] & slugs$Date.x==out$Date2[i])
  if (length(pos)==0){
    nomatch = rbind(nomatch,out[i,])
    print(i)
  } else {
    out$Slug.activity.density[i] = slugs$Slug.activity.density[pos]
    out$GDD.SampleDays[i] = slugs$GDD.SampleDays[pos]
    out$Rain.SampleDays[i] = slugs$Rain.SampleDays[pos]
    out$p.soy[i] = slugs$p.soy[pos]
    out$p.corn[i] = slugs$p.corn[pos]
    out$p.seminatural[i] = slugs$p.seminatural[pos]
    out$Ground.cover.or.crop[i] = slugs$Ground.cover.or.crop[pos]
    out$Interval[i] = slugs$Interval[pos]
    out$Carabid.activity.density[i] = slugs$Carabid.activity.density[pos]
  }
  out$Feeding.guild[i] = guilds$Feeding_guild[match(out$Species[i],guilds$Species)]
}
out$Ground.cover.or.crop2 = factor(out$Ground.cover.or.crop,levels = c(
  "Corn", "Soybean", "Corn stubble", "Soybean stubble",
  "Corn stubble then soybean",
  "Corn stubble then tilled", "Tilled then soybean",
  "Tilled then corn", "Rye then tilled", "Rye then corn",
  "Crimson clover", "Vetch cover crop")) #took out "Weed stubble then corn", "Rye", "Wheat", "Wheat then corn"
out$Feeding.guild2 = factor(out$Feeding.guild, levels=c('Carnivorous','Omnivorous'))

sguilds = apply(array(species),1,function(x){unique(out$Feeding.guild[which(out$Species==x)])})
names(sguilds) = species
sguilds


# Quick visual exploration
plot(out$Species2,out$Slug.activity.density) #kinda related
plot(out$Year2,out$p.corn) #more corn in landscape surrounding 2023 sample sites
plot(out$Year2,out$p.soy) #more soybean in landscape surrounding 2022 sample sites
#do not include year in models


# Prepare some covariates for modeling
out$Slug.activity.density.z = (out$Slug.activity.density - mean(out$Slug.activity.density,na.rm=T)) / sd(out$Slug.activity.density,na.rm=T)
out$Carabid.activity.density.z = (out$Carabid.activity.density - mean(out$Carabid.activity.density,na.rm=T)) / sd(out$Carabid.activity.density,na.rm=T)
out$GDD.SampleDays.z = (out$GDD.SampleDays - mean(out$GDD.SampleDays,na.rm=T)) / sd(out$GDD.SampleDays,na.rm=T)
out$Rain.SampleDays.z = (out$Rain.SampleDays - mean(out$Rain.SampleDays,na.rm=T)) / sd(out$Rain.SampleDays,na.rm=T)
out$p.corn.z = (out$p.corn - mean(out$p.corn,na.rm=T)) / sd(out$p.corn,na.rm=T)
out$p.soy.z = (out$p.soy - mean(out$p.soy,na.rm=T)) / sd(out$p.soy,na.rm=T)
out$p.seminatural.z = (out$p.seminatural - mean(out$p.seminatural,na.rm=T)) / sd(out$p.seminatural,na.rm=T)

##Adding tillage##
out$Tilled = 'No' # Add tillage
out$Tilled[grep('tilled',out$Ground.cover.or.crop,ignore.case=T)] = 'Yes'
out$Tilled2 = as.factor(out$Tilled)
out$Obs = 1:nrow(out)

#curating month
out$Month = month(out$Date2)
out$Month2 = as.factor(out$Month)


###Models##

# Summarize mollusk positives and negatives
COItally = apply(array(c('No','Yes')),1,function(x){length(which(dat$COI.gel==x))})
COItally / sum(COItally) #63.5% mollusk positive
png('./plots/predation tally.png',res=300,height=480*3,width=480*3)
par(oma=c(0,0,0,0),mar=c(5,5,1,1),cex.lab=2,cex.axis=1.5)
barplot(COItally,ylim=c(0,350),names.arg=c('No','Yes'),xlab='Mollusk detection',ylab='No. beetles',col=c('gray','black'))
abline(h=0)
dev.off()


#Stacked barplot OF MOLLUSK PREDATION OVER TIME 
months = levels(out$Month2)
library(RColorBrewer)
pal = brewer.pal(n = length(species), name = "Paired")
png('./plots/no.positive22 by species and month_stacked.png',res=300,width=480*3*2,height=480*3)
par(oma=c(0,0,0,0),mar=c(5,5,1,1),cex.lab=2,cex.axis=1.5)
plot(x=c(0,(length(months)*length(species))+4),y=c(0,80),col='white',xlab='Month',ylab='No. mollusk positive',xaxt='n',cex.lab=2,bty='n')
#axis(1,labels=c('March','April','May','June'),at=seq(5,40,10),cex.axis=1.5,tick=F)
axis(1,labels=c('March','April','May','June'),at=seq(3.5,38.5,10),cex.axis=1.5,tick=F)
xi = 0
for (i in 1:length(months)){
  if (i==1){
    
  } else {
    xi = xi + 1
  }
  for (j in 1:length(species)){
    out2 = out[which(out$Species==species[j] & out$Month==months[i]),]
    slug.pos = sum(out2$Slug_positive,na.rm=T)
    slug.neg = sum(out2$Slug_negative,na.rm=T)
    if (nrow(out2)==0){
    } else {
      polygon(x=c(xi,xi+1,xi+1,xi),y=c(0,0,rep(slug.pos,2)),col=pal[j],border=pal[j])
      polygon(x=c(xi,xi+1,xi+1,xi),y=c(rep(slug.pos,2),rep(slug.pos+slug.neg,2)),col=pal[j],density=30,angle=45)
    }
    xi = xi + 1
  }
}
abline(h=0)
legend('topright',legend= lapply(species, function(x) bquote(italic(.(x)))),col=pal,pch=15,bty='n')
text(1,75,labels='-',cex=1.5)
polygon(c(2,3,3,2),c(73,73,77,77),col='black',density=30,angle=45)
text(1,70,labels='+',cex=1.5)
polygon(c(2,3,3,2),c(68,68,72,72),col='black')
dev.off()


# Model slug predation as a function of slug activity-density, carabid activity-density, and environmental covariates
#Model 1

mod1 = glmmTMB(cbind(Slug_positive,Slug_negative) ~ Slug.activity.density.z + Carabid.activity.density.z + GDD.SampleDays.z + Rain.SampleDays.z + p.corn.z + p.soy.z + p.seminatural.z + Tilled2 + (1|Species2) + (1|Date2), data=out, family='binomial')
check_collinearity(mod1)
coefs1 = coefficients(summary(mod1))$cond[,'Estimate'] #get model estimates
exp(coefs1) #convert from log-odds to odds
summary (mod1)


#Does beetle species influence the probability of slug predation detection
#Model 2

mod2 = glmmTMB(cbind(Slug_positive,Slug_negative) ~ Species2 + (1|Site2)+(1|Date2), data=out, family='binomial')
check_collinearity(mod2)
coefs2 = coefficients(summary(mod2))$cond[,'Estimate'] 
exp(coefs2) 
summary(mod2)

png('./plots/predation vs beetle species.png',res=300, width=480*3*1.5,height=480*3)
par(oma=c(0,0,0,0),mar=c(10,5,3,1),cex.axis=1.5,cex.lab=2)
plot(out$Species2,out$Prop.positive, ylab='Prop. mollusk positive',xlab='',xaxt='n',col=alpha('darkslategray4',0.3),border=alpha('darkslategray4',0.4),medcol='darkslategray4',staplecol='darkslategray4',whiskcol='darkslategray4',outcol='darkslategray4',outpch=16,outcex=0.5)
text(x=1:length(levels(out$Species2)),y=par("usr")[3] - 0.05,labels=species.short[match(levels(out$Species2),species)],srt=45,adj=1,xpd=TRUE,cex=0.9)
mtext(1,line=5,text='Carabid species',cex=2)
dev.off()


# Modified whiskers_predation by species

newdat2=data.frame(Species2 = levels(out$Species2))
newdat2$Species2 = factor(newdat2$Species2,levels = levels(out$Species2))
pred_link2 = predict(mod2,newdata = newdat2,type = "link",se.fit = TRUE,re.form = NA   # fixed effects only))

newdat2$fit = plogis(pred_link2$fit)
newdat2$lwr = plogis(pred_link2$fit - 1.96 * pred_link2$se.fit)
newdat2$upr = plogis(pred_link2$fit + 1.96 * pred_link2$se.fit)

labels_clean = species.short[match(newdat2$Species2, species)]
labels_clean[is.na(labels_clean)] = as.character(newdat2$Species2)

png('./plots/predation_vs_beetle_species_modelled.png',
    res = 300,
    width = 480*3*1.5,
    height = 480*3)

par(oma = c(0,0,0,0),
  mar = c(12,5,3,1),  # extra space for labels
  cex.axis = 1.5,
  cex.lab = 2)

xpos <- seq_along(newdat2$Species2)

# Empty plot (for gridlines first)
plot(xpos, newdat2$fit,
  type = "n",
  ylim = c(0, 1),
  xlim = c(0.5, length(xpos) + 0.5),
  xaxt = "n",
  xlab = "",
  ylab = "Prop. mollusk positive")

# Gridlines
abline(h = seq(0,1,0.2), col = "grey90")

# Points
points(xpos, newdat2$fit,
  pch = 16,
  cex = 1.8,
  col = "darkslategray4")

arrows(xpos, newdat2$lwr,
  xpos, newdat2$upr,
  angle = 90,
  code = 3,
  length = 0.05,
  col = "darkslategray4",
  lwd = 2)

text(xpos, par("usr")[3] - 0.05,
  labels = labels_clean,
  srt = 45,
  adj = 1,
  xpd = TRUE,
  cex = 1)

mtext(1, line = 8, text = "Carabid species", cex = 2)

dev.off()

#Does ground covertype have an effect on predation 
#Model 3

mod3 = glmmTMB(cbind(Slug_positive,Slug_negative) ~ Ground.cover.or.crop2+(1|Species2)+(1|Date2), data=out, family='binomial')
check_collinearity(mod3) 
coefs3 = coefficients(summary(mod3))$cond[,'Estimate'] 
exp(coefs3) 
summary(mod3)

png('./plots/predation vs ground cover.png',res=300, width=480*3*1.5,height=480*3)
par(oma=c(0,0,0,0),mar=c(10,5,3,1),cex.axis=1.5,cex.lab=2)
plot(out$Ground.cover.or.crop2,out$Prop.positive, ylab='Prop. mollusk positive',xlab='',xaxt='n',col=alpha('darkgoldenrod4',0.3),border=alpha('darkgoldenrod4',0.4),medcol='darkgoldenrod4',staplecol='darkgoldenrod4',whiskcol='darkgoldenrod4',outcol='darkgoldenrod4',outpch=16,outcex=0.5)
text(x=1:length(levels(out$Ground.cover.or.crop2)),y=par("usr")[3] - 0.05,labels=levels(out$Ground.cover.or.crop2),srt=45,adj=1,xpd=TRUE,cex=0.9)
mtext(1,line=6,text='Cover type',cex=2)
dev.off()

## Modified for whiskers and dots -Does ground covertype have an effect on predation 
newdat=data.frame(Ground.cover.or.crop2 = levels(out$Ground.cover.or.crop2))
pred = predict(mod3,newdata = newdat,type = "link",se.fit = TRUE,re.form = NA)
newdat$fit = plogis(pred$fit)
newdat$lwr = plogis(pred$fit - 1.96 * pred$se.fit)
newdat$upr = plogis(pred$fit + 1.96 * pred$se.fit)

png('./plots/predation_vs_ground_cover_dots_whiskers.png',
    res = 300, width = 480 * 3 * 1.5, height = 480 * 3)
par(oma = c(0, 0, 0, 0),
    mar = c(10, 5, 3, 1),
    cex.axis = 1.5,
    cex.lab = 2)
xpos <- seq_len(nrow(newdat))
plot(xpos, newdat$fit,ylim = c(0, 1),pch = 16,cex = 1.5,col = "darkgoldenrod4",xlab = "",ylab = "Prop. mollusk-positive",xaxt = "n")

arrows(xpos, newdat$lwr,xpos, newdat$upr,angle = 90,code = 3,length = 0.05,lwd = 2,col = "darkgoldenrod4")
axis(1, at = xpos, labels = FALSE)
text(x = xpos,y = par("usr")[3] - 0.05,labels = newdat$Ground.cover.or.crop2,srt = 45,adj = 1,xpd = TRUE,cex = 1.2)
mtext(1, line = 7, text = "Cover type", cex = 2)

dev.off()


#Does the season have an effect on predation probabilities
#Model 4

mod4 = glmmTMB(cbind(Slug_positive,Slug_negative) ~ Month2 + (1|Species2)+(1|Date2), data=out, family='binomial')
coefs4 = coefficients(summary(mod4))$cond[,'Estimate'] 
exp(coefs4)
summary(mod4)

png('./plots/predation vs month.png',res=300,height=480*3,width=480*3)
par(oma=c(0,0,0,0),mar=c(5,5,1,1),cex.lab=2,cex.axis=1.5)
plot(out$Month2,out$Prop.positive,ylab='Prop. mollusk positive',xlab='Month',xaxt='n',col=alpha('black',0.3),border=alpha('black',0.4),medcol='black',staplecol='black',whiskcol='black',outcol='black',outpch=16,outcex=0.5)
text(x=1:length(levels(out$Month2)),y=par("usr")[3] - 0.05,labels=c('March','April','May','June'),srt=45,adj=1,xpd=TRUE,cex=0.9)
dev.off() 


#Does feeding guild have an effect on predation probabilities
#Model 5 

mod5 = glmmTMB(cbind(Slug_positive,Slug_negative) ~ Feeding.guild2 + (1|Species2)+(1|Date2), data=out, family='binomial')
coefs5 = coefficients(summary(mod5))$cond[,'Estimate'] #get model estimates
exp(coefs5)
summary (mod5)

png('./plots/predation vs guild1.png',res=300, width=480*3,height=480*3)
par(oma=c(0,0,0,0),mar=c(5,5,3,1),cex.axis=1,cex.lab=2)
plot(out$Feeding.guild2,out$Prop.positive, ylab='Prop. mollusk positive',xlab='Feeding guild',col=alpha('black',0.3),border=alpha('black',0.4),medcol='black',staplecol='black',whiskcol='black',outcol='black',outpch=16,outcex=0.5)
#text(x=1:length(levels(out$Feeding.guild2)),y=par("usr")[3] - 0.05,labels=levels(out$Feeding.guild2),srt=0,adj=1,xpd=TRUE,cex=0.9)
#mtext(1,line=5,text='Feeding guild',cex=2)
dev.off()



