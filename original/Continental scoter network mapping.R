all_res<-read.csv("duck_nodes.csv",header=TRUE)
all_res<-na.omit(all_res)
all_res$spew<-paste(all_res$species,all_res$ew,sep=".")

library(igraph)
library(reshape)
library(plyr)
library(dplyr)
library(ggplot2)
library(keyplayer)
library(rgdal)
library(sp)
library(mapdata)
library(scales)
library(lubridate)
library(sf)
library(geosphere)
library(rnaturalearth)
library(tidyverse)
library(scatterpie)
library(lme4)

# General network ---------------------------------------------------------

nodes<-ddply(all_res,.(to),summarize,weight=sum(wt_ew),lon=mean(lon),lat=mean(lat))
links<-ddply(all_res,.(from,to),summarize,weight=sum(wt_ew))
links<-na.omit(links)

net <- graph_from_data_frame(d=links, vertices=nodes, directed=T)
net <- igraph::simplify(net, remove.multiple = F, remove.loops = T)

V(net)$size<-(V(net)$weight)/5
V(net)$frame.color<-"black"
E(net)$arrow.size <- .2
E(net)$edge.color <- "black"
E(net)$width <- E(net)$weight/10
V(net)$label<-NA
coordinates<-as.matrix(nodes[,3:4])

colrs_st<- c("red","gold","green","blue")
colrs_sp <- c("blue","yellow","green")
colrs_st2<- c("gold","green","blue","red")

nodes_sp<-ddply(all_res,.(to,species),summarize,weight=sum(wt_ew))
nodes_sp<-reshape(data=nodes_sp,v.names="weight",timevar="species",idvar="to",direction="wide")
nodes_sp[is.na(nodes_sp)] <- 0

nodes_sea<-ddply(all_res,.(to,season),summarize,weight=sum(wt_ew))
nodes_sea<-reshape(data=nodes_sea,v.names="weight",timevar="season",idvar="to",direction="wide")
nodes_sea[is.na(nodes_sea)] <- 0

nodes_ew<-ddply(all_res,.(to,ew),summarize,weight=sum(wt_ew))
nodes_ew<-reshape(data=nodes_ew,v.names="weight",timevar="ew",idvar="to",direction="wide")
nodes_ew[is.na(nodes_ew)] <- 0

nodes_spew<-ddply(all_res,.(to,spew),summarize,weight=sum(wt_ew))
nodes_spew<-reshape(data=nodes_spew,v.names="weight",timevar="spew",idvar="to",direction="wide")
nodes_spew[is.na(nodes_spew)] <- 0

stage<-nodes_sea[,2:5]
stage<-t(as.matrix(stage))
stage<-split(stage, rep(1:ncol(stage), each = nrow(stage)))
species<-nodes_sp[,2:4]
species<-t(as.matrix(species))
species<-split(species, rep(1:ncol(species), each = nrow(species)))
ew<-nodes_ew[,2:3]
ew<-t(as.matrix(ew))
ew<-split(ew, rep(1:ncol(ew), each = nrow(ew)))
species.ew<-nodes_spew[,2:7]
species.ew<-t(as.matrix(species.ew))
species.ew<-split(species.ew, rep(1:ncol(species.ew), each = nrow(species.ew)))

plot(net, vertex.shape="pie", vertex.pie=species,
     vertex.pie.color=list(colrs_sp),edge.color="black",layout=coordinates)
legend("bottomleft",c("Black scoter","Surf scoter","White-winged scoter"),cex=.8,
       col=c("blue","green","yellow"),pch=c(15,15,15,15),pt.cex=2,bty="n")
plot(net, vertex.shape="pie", vertex.pie=stage,
     vertex.pie.color=list(colrs_st2),edge.color="black",layout=coordinates)
legend("bottomleft",c("Winter","Spring Migration","Breeding","Fall Migration"),cex=.8,
       col=c("blue","green","red","gold"),pch=c(15,15,15,15),pt.cex=2,bty="n")

# Species and species-by-season networks ------------------------

nodes_ss<-ddply(all_res,.(to,species,season),summarize,weight=sum(wt_ew))
nodes_ss<-reshape(data=nodes_ss,v.names="weight",timevar="to",idvar=c("species","season"),direction="wide")
ss<-paste(nodes_ss$species,nodes_ss$season,sep="_")
nodes_ss<-nodes_ss[,-(1:2)]
nodes_ss<-t(as.matrix(nodes_ss))
nodes_ss<-as.data.frame(nodes_ss)
colnames(nodes_ss)<-ss
rownames(nodes_ss)<-c(1:88)
nodes_ss<-nodes_ss[,order(names(nodes_ss))]
nodes_ss[is.na(nodes_ss)] <- 0

links_sp<-ddply(all_res,.(from,to,species),summarize,weight=sum(wt_ew),weight_sp=sum(wt_ew))
links_sp<-na.omit(links_sp)
links_sea<-ddply(all_res,.(from,to,season),summarize,weight=sum(wt_ew),weight_sp=sum(wt_ew))
links_sea<-na.omit(links_sea)

net_sp <- graph_from_data_frame(d=links_sp, vertices=nodes_sp, directed=T)
net_sp <- igraph::simplify(net_sp, remove.multiple = F, remove.loops = T)
E(net_sp)$arrow.size <- .5
E(net_sp)$edge.color <- "black"
E(net_sp)$width <- E(net_sp)$weight/15
V(net_sp)$label<-NA

stage_b<-nodes_ss[,1:4] 
stage_s<-nodes_ss[,5:8] 
stage_w<-nodes_ss[,9:12] 

add<-function(x,n) {
  for (i in 1:nrow(x)) {
    if (rowSums(x[i,]) == 0) {
      x[i,n]<-1}
  }
  x
}

stage_b<-add(stage_b,4)
stage_s<-add(stage_s,4)
stage_w<-add(stage_w,4)
stage_b<-t(as.matrix(stage_b))
stage_s<-t(as.matrix(stage_s))
stage_w<-t(as.matrix(stage_w))
stage_b<-split(stage_b, rep(1:ncol(stage_b), each = nrow(stage_b)))
stage_s<-split(stage_s, rep(1:ncol(stage_s), each = nrow(stage_s)))
stage_w<-split(stage_w, rep(1:ncol(stage_w), each = nrow(stage_w)))

net.susc<- net_sp - E(net_sp)[E(net_sp)$species=="BLSC"]
net.susc <-net.susc- E(net.susc)[E(net.susc)$species=="WWSC"]
Isolated = which(degree(net.susc)==0)
net.susc<-delete.vertices(net.susc,Isolated)
coordinates.susc<-coordinates[-Isolated,]
stage_s<-stage_s[-Isolated]
V(net.susc)$size<-(V(net.susc)$weight.SUSC)/4
V(net.susc)$frame.color<-"black"
E(net.susc)$arrow.size <- .2
E(net.susc)$edge.color <- "black"
E(net.susc)$width <- E(net.susc)$weight/10
V(net.susc)$label<-NA
plot(net.susc, vertex.color="green",layout=coordinates.susc)
plot(net.susc,vertex.shape="pie", vertex.pie=stage_s,vertex.pie.color=list(colrs_st),layout=coordinates.susc)

net.wwsc<- net_sp - E(net_sp)[E(net_sp)$species=="BLSC"]
net.wwsc <-net.wwsc- E(net.wwsc)[E(net.wwsc)$species=="SUSC"]
Isolated = which(degree(net.wwsc)==0)
net.wwsc<-delete.vertices(net.wwsc,Isolated)
coordinates.wwsc<-coordinates[-Isolated,]
stage_w<-stage_w[-Isolated]
V(net.wwsc)$size<-(V(net.wwsc)$weight.WWSC)/2
V(net.wwsc)$frame.color<-"black"
E(net.wwsc)$arrow.size <- .2
E(net.wwsc)$edge.color <- "black"
E(net.wwsc)$width <- E(net.wwsc)$weight/10
V(net.wwsc)$label<-NA
plot(net.wwsc, vertex.color="gold",layout=coordinates.wwsc)
plot(net.wwsc, vertex.shape="pie", vertex.pie=stage_w,vertex.pie.color=list(colrs_st),layout=coordinates.wwsc)

net.blsc<- net_sp - E(net_sp)[E(net_sp)$species=="SUSC"]
net.blsc <-net.blsc- E(net.blsc)[E(net.blsc)$species=="WWSC"]
Isolated = which(degree(net.blsc)==0)
net.blsc<-delete.vertices(net.blsc,Isolated)
coordinates.blsc<-coordinates[-Isolated,]
stage_b<-stage_b[-Isolated]
V(net.blsc)$size<-(V(net.blsc)$weight.BLSC)/4
V(net.blsc)$frame.color<-"black"
E(net.blsc)$arrow.size <- .2
E(net.blsc)$edge.color <- "black"
E(net.blsc)$width <- E(net.blsc)$weight/10
V(net.blsc)$label<-NA
plot(net.blsc, vertex.color="blue",layout=coordinates.blsc)
plot(net.blsc,vertex.shape="pie", vertex.pie=stage_b,vertex.pie.color=list(colrs_st),layout=coordinates.blsc)

# Seasonal networks -------------------------

res_sea<-all_res[!(all_res$type==0),]
res_sea<-droplevels(res_sea)
nodes_type<-ddply(res_sea,.(to,stage),summarize,weight=sum(wt_ew))
nodes_type<-reshape(data=nodes_type,v.names="weight",timevar="stage",idvar="to",direction="wide")
nodes_type[is.na(nodes_type)] <- 0
links_type<-ddply(res_sea,.(from,to,type2),summarize,weight=sum(wt_ew))
links_type<-na.omit(links_type)

net_sea <- graph_from_data_frame(d=links_type, vertices=nodes_type, directed=T)
net_sea <- igraph::simplify(net_sea, remove.multiple = F, remove.loops = T)
E(net_sea)$arrow.size <- .2
E(net_sea)$edge.color <- "black"
V(net_sea)$frame.color<-"black"
E(net_sea)$width <- E(net_sea)$weight/10
V(net_sea)$label<-NA

net.w<- net_sea - E(net_sea)[E(net_sea)$type2=="SM"]
net.w <-net.w- E(net.w)[E(net.w)$type2=="WM"]
net.w <-net.w- E(net.w)[E(net.w)$type2=="B"]
Isolated = which(degree(net.w)==0)
net.w<-delete.vertices(net.w,Isolated)
coordinates.w<-coordinates[-Isolated,]
V(net.w)$size<-(V(net.w)$weight.W)/2
plot(net.w, vertex.color="blue",
     edge.color="black",layout=coordinates.w)

net.b<- net_sea - E(net_sea)[E(net_sea)$type2=="SM"]
net.b <-net.b- E(net.b)[E(net.b)$type2=="WM"]
net.b <-net.b- E(net.b)[E(net.b)$type2=="W"]
Isolated = which(degree(net.b)==0)
net.b<-delete.vertices(net.b,Isolated)
coordinates.b<-coordinates[-Isolated,]
V(net.b)$size<-(V(net.b)$weight.B)/2
plot(net.b, vertex.color="red",
     edge.color="black",layout=coordinates.b)

net.sm<- net_sea - E(net_sea)[E(net_sea)$type2=="WM"]
net.sm <-net.sm- E(net.sm)[E(net.sm)$type2=="W"]
net.sm <-net.sm- E(net.sm)[E(net.sm)$type2=="B"]
V(net.sm)$size<-(V(net.sm)$weight.S)/2
plot(net.sm, vertex.color="green",
     edge.color="black",layout=coordinates)

net.wm<- net_sea - E(net_sea)[E(net_sea)$type2=="SM"]
net.wm <-net.wm- E(net.wm)[E(net.wm)$type2=="B"]
net.wm <-net.wm- E(net.wm)[E(net.wm)$type2=="W"]
V(net.wm)$size<-(V(net.wm)$weight.M)/2
plot(net.wm, vertex.color="yellow",
     edge.color="black",layout=coordinates)

# Get modularity scores and assign communities -----------------------------------------------

colrs <- adjustcolor( c("tomato", "violet", "gold", "yellowgreen"), alpha=.9)

net.mod<-as.undirected(net)
clp<-cluster_leiden(net.mod)
V(net)$community <- clp$membership
plot(net, vertex.color=colrs[V(net)$community],layout=coordinates)
modularity(clp)

net.blsc.mod<-as.undirected(net.blsc)
clp<-cluster_louvain(net.blsc.mod)
V(net.blsc)$community <- clp$membership
plot(net.blsc, vertex.color=colrs[V(net.blsc)$community],layout=coordinates.blsc)
modularity(clp)

net.susc.mod<-as.undirected(net.susc)
clp<-cluster_louvain(net.susc.mod)
V(net.susc)$community <- clp$membership
plot(net.susc, vertex.color=colrs[V(net.susc)$community],layout=coordinates.susc)
modularity(clp)

net.wwsc.mod<-as.undirected(net.wwsc)
clp<-cluster_leiden(net.wwsc.mod)
V(net.wwsc)$community <- clp$membership
plot(net.wwsc, vertex.color=colrs[V(net.wwsc)$community],layout=coordinates.wwsc)
modularity(clp)

# Mapping functions and basemap ----------------------------------

lines<-function(network,coordinates) {
  lines.list <- list()
  links<-as.data.frame(cbind(as_edgelist(network),E(network)$weight))
  nodes<-as.data.frame(vertex_attr(network,index=V(network)))
  nodes<-cbind(nodes,coordinates)
  for(i in 1:nrow(links))  {
    node1 <- nodes[nodes$name == links[i,]$V1,]
    node2 <- nodes[nodes$name == links[i,]$V2,]
    arc <- gcIntermediate( c(node1[1,]$lon, node1[1,]$lat), 
                         c(node2[1,]$lon, node2[1,]$lat), 
                         n=1000, addStartEnd=TRUE )
  l <- list(as.matrix(arc))
  lines.list[[i]] <- SpatialLines(list(Lines(list(Line(l)), ID=as.character(i))))
  }
  my.lines <- do.call("rbind", lines.list)
  sm.lines <- SpatialLinesDataFrame(my.lines,data.frame(links) )
  sm.sf<-st_as_sf(sm.lines,crs=4326,agr="constant")
  st_crs(sm.sf)=4326
  sm.sf$V3<-as.numeric(sm.sf$V3)
  sm.sf<-st_transform(sm.sf,5070)
  sm.sf
}

hubs<-function(network,coordinates) {
  nodes<-as.data.frame(vertex_attr(network,index=V(network)))
  nodes<-cbind(nodes,coordinates)
  nodes.sf<-st_as_sf(nodes,coords=c("lon","lat"),crs=4326,agr="constant")
  nodes.sf<-st_transform(nodes.sf,5070)
  nodes.sf
}

maps<-function(points,stage) {
  points<-as.data.frame(points)
  stage<-t(as.data.frame(stage))
  colnames(stage)<-c("B","F","S","W")
  maps<-cbind(points,stage)
  maps<- maps %>%
    mutate(lon = unlist(map(maps$geometry,1)),
           lat = unlist(map(maps$geometry,2)))
  maps$name<-as.numeric(maps$name)
  maps$community<-as.factor(maps$community)
  maps2<-sapply(levels(maps$community),function(x) as.integer(x == maps$community))
  maps<-cbind(maps,maps2)
  maps<-maps[,-c(3:4)]
  maps
}

proj<-CRS("+proj=aea   +lat_1=30 +lat_2=70 +lat_0=50 +lon_0=-140 +x_0=0 +y_0=0")
land10 <- ne_download(scale = 10, type = 'land', category = 'physical',returnclass='sf',destdir = getwd())
world <- st_read("ne_10m_land.shp",crs=4326)

area<-st_transform(world,crs=5070)
area <- st_crop(area, xmin = -4811850, xmax =3559385,ymin=205857,ymax=6102700)

g<-ggplot()+geom_sf(data = area, fill = "grey90")+theme_bw()+ guides(color="none")+theme(panel.grid.major = element_line(colour = 'transparent'))+
  labs(size="# movements")+xlab(NULL)+ylab(NULL)+scale_alpha(guide=NULL)

# General maps ------------------------------------------------------------

lines.all<-lines(net,coordinates)
points.all<-hubs(net,coordinates)

maps.all<-as.matrix(nodes_sea[,2:5])
sp.all<-as.matrix(nodes_sp[,2:4])
ew.all<-as.matrix(nodes_ew[,2:3])
maps.all<-cbind(points.all,maps.all,sp.all,ew.all)
maps.all <- maps.all %>%
  mutate(lon = unlist(map(maps.all$geometry,1)),
         lat = unlist(map(maps.all$geometry,2)))
st_geometry(maps.all)<-NULL
maps.all$name<-as.numeric(maps.all$name)
maps.all<-maps.all[,-(3:5)]
maps.all$community<-as.factor(maps.all$community)
maps.all<-cbind(maps.all[1:2], sapply(levels(maps.all$community), 
                                        function(x) as.integer(x == maps.all$community)), maps.all[4:14])

colrs_ew<-c("dark grey","white")
colrs_st3<-c("blue","green","red","yellow")
colrs_sp2<-c("blue","green","yellow")

#Seasonal pies
g+geom_sf(data=lines.all,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight*2000), data=maps.all,
    cols=c("weight.W","weight.S","weight.B","weight.F"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=colrs_st3,name = "Season", labels = c("Winter", "Spring","Breeding","Fall"))
ggsave("all_season.png")

#Species pies
g+geom_sf(data=lines.all,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight*2000), data=maps.all,color="black",size=0.01,
                  cols=c("weight.BLSC","weight.SUSC","weight.WWSC"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=colrs_sp2,name = "Species", labels = c("BLSC", "SUSC", "WWSC"))
ggsave("all_species.png")

#Regional pies
g+geom_sf(data=lines.all,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight*2000), data=maps.all,
                  cols=c("weight.east","weight.west"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=colrs_ew,name = "Species", labels = c("East","West"))
ggsave("all_region.png")

#Modules
g+geom_sf(data=lines.all,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight*2000), data=maps.all,
                  cols=c("1","2","3","4"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=colrs,name = "Group", labels = c("1", "2","3","4"))
ggsave("all_groups.png")

# Seasonal maps -----------------------------------------------------------

lines.w<-lines(net.w,coordinates.w)
points.w<-hubs(net.w,coordinates.w)
lines.b<-lines(net.b,coordinates.b)
points.b<-hubs(net.b,coordinates.b)
lines.sm<-lines(net.sm,coordinates)
points.sm<-hubs(net.sm,coordinates)
lines.wm<-lines(net.wm,coordinates)
points.wm<-hubs(net.wm,coordinates)

#Winter maps
maps.w <- points.w %>%
  mutate(lon = unlist(map(points.w$geometry,1)),
         lat = unlist(map(points.w$geometry,2)))
st_geometry(maps.w)<-NULL
maps.w$name<-as.numeric(maps.w$name)
maps.w<-maps.w[,-c(2:3,5:15,17:19)]
maps.w$size<-maps.w$weight.W.west+maps.w$weight.W.east
maps.w$"1"<-1
maps.w$"0"<-0

g+geom_sf(data=lines.w,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=size*6000), data=maps.w,
                  cols=c("0","1"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=c("blue","white"),guide="none")
ggsave("winter.png")

g+geom_sf(data=lines.w,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=size*6000), data=maps.w,
                  cols=c("weight.W.east","weight.W.west"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=c("blue","light blue"),name = "Region", labels = c("East","West"))
ggsave("winter_regions.png")

#Breeding maps
maps.b <- points.b %>%
  mutate(lon = unlist(map(points.b$geometry,1)),
         lat = unlist(map(points.b$geometry,2)))
st_geometry(maps.b)<-NULL
maps.b$name<-as.numeric(maps.b$name)
maps.b<-maps.b[,-c(2:5,7:9,11:19)]
maps.b$size<-maps.b$weight.B.west+maps.b$weight.B.east
maps.b$"1"<-1
maps.b$"0"<-0

g+geom_sf(data=lines.b,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=size*6000), data=maps.b,
                  cols=c("0","1"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=c("red","white"),guide="none")
ggsave("breeding.png")

g+geom_sf(data=lines.b,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=size*6000), data=maps.b,
                  cols=c("weight.B.east","weight.B.west"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=c("red","pink"),name = "Region", labels = c("East","West"))
ggsave("breeding_regions.png")

#Spring maps
maps.sm <- points.sm %>%
  mutate(lon = unlist(map(points.sm$geometry,1)),
         lat = unlist(map(points.sm$geometry,2)))
st_geometry(maps.sm)<-NULL
maps.sm$name<-as.numeric(maps.sm$name)
maps.sm<-maps.sm[,-c(2,4:6,8,10,13:14,16:19)]
maps.sm$weight.west<-maps.sm$weight.SM.west+maps.sm$weight.S.west+maps.sm$weight.BM.west
maps.sm$weight.east<-maps.sm$weight.SM.east+maps.sm$weight.S.east+maps.sm$weight.BM.east
maps.sm$size<-maps.sm$weight.west+maps.sm$weight.east
maps.sm$"1"<-1
maps.sm$"0"<-0

g+geom_sf(data=lines.sm,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=size*6000), data=maps.sm,
                  cols=c("0","1"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=c("green","white"),guide="none")
ggsave("spring.png")

g+geom_sf(data=lines.sm,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=size*6000), data=maps.sm,
                  cols=c("weight.east","weight.west"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=c("forestgreen","green"),name = "Region", labels = c("East","West"))
ggsave("spring_regions.png")

#Fall maps
maps.wm <- points.wm %>%
  mutate(lon = unlist(map(points.wm$geometry,1)),
         lat = unlist(map(points.wm$geometry,2)))
st_geometry(maps.wm)<-NULL
maps.wm$name<-as.numeric(maps.wm$name)
maps.wm<-maps.wm[,-c(3,6:7,9:12,15,18:19)]
maps.wm$weight.west<-maps.wm$weight.WM.west+maps.wm$weight.M.west+maps.wm$weight.MM.west
maps.wm$weight.east<-maps.wm$weight.WM.east+maps.wm$weight.M.east+maps.wm$weight.MM.east
maps.wm$size<-maps.wm$weight.west+maps.wm$weight.east
maps.wm$"1"<-1
maps.wm$"0"<-0

g+geom_sf(data=lines.wm,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=size*6000), data=maps.wm,
                  cols=c("0","1"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=c("yellow","white"),guide="none")
ggsave("fall.png")

g+geom_sf(data=lines.wm,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=size*6000), data=maps.wm,
                  cols=c("weight.east","weight.west"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=c("darkgoldenrod1","cornsilk"),name = "Region", labels = c("East","West"))
ggsave("fall_regions.png")

# Species maps ---------------------------------------------------

lines.blsc<-lines(net.blsc,coordinates.blsc)
points.blsc<-hubs(net.blsc,coordinates.blsc)
lines.susc<-lines(net.susc,coordinates.susc)
points.susc<-hubs(net.susc,coordinates.susc)
lines.wwsc<-lines(net.wwsc,coordinates.wwsc)
points.wwsc<-hubs(net.wwsc,coordinates.wwsc)

points.blsc<-points.blsc[,-c(3:7)]
points.susc<-points.susc[,-c((2:3),(5:7))]
points.wwsc<-points.wwsc[,-c((2),(4:7))]

maps.blsc<-maps(points.blsc,stage_b)
maps.susc<-maps(points.susc,stage_s)
maps.wwsc<-maps(points.wwsc,stage_w)

colrs_blsc<-colrs[c(1,4)]
colrs_susc<-colrs[c(2,4)]
colrs_wwsc<-colrs[c(3,2,4)]

#Seasonal pies BLSC
g+geom_sf(data=lines.blsc,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight.BLSC*2500), data=maps.blsc,
                  cols=c("W","S","B","F"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=colrs_st3,name = "Season", labels = c("Winter", "Spring","Breeding","Fall"))
ggsave("blsc_season.png")

#Modules BLSC
g+geom_sf(data=lines.blsc,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight.BLSC*2000), data=maps.blsc,
                  cols=c("1","2"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=colrs_blsc,name = "Group", labels = c("1", "2"))
ggsave("blsc_groups.png")

#Seasonal pies SUSC
g+geom_sf(data=lines.susc,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight.SUSC*4000), data=maps.susc,
                  cols=c("W","S","B","F"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=colrs_st3,name = "Season", labels = c("Winter", "Spring","Breeding","Fall"))
ggsave("susc_season.png")

#Modules SUSC
g+geom_sf(data=lines.susc,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight.SUSC*4000), data=maps.susc,
                  cols=c("1","2"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=colrs_susc,name = "Group", labels = c("1", "2"))
ggsave("susc_groups.png")

#Seasonal pies WWSC
g+geom_sf(data=lines.wwsc,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight.WWSC*4000), data=maps.wwsc,
                  cols=c("W","S","B","F"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=colrs_st3,name = "Season", labels = c("Winter", "Spring","Breeding","Fall"))
ggsave("wwsc_season.png")

#Modules WWSC
g+geom_sf(data=lines.wwsc,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight.WWSC*4000), data=maps.wwsc,
                  cols=c("1","2","3"),alpha=0.9)+coord_sf(expand=FALSE)+
  scale_fill_manual(values=colrs_wwsc,name = "Group", labels = c("1", "2","3"))
ggsave("wwsc_groups.png")


# Analysis ----------------------------------------------------------------

library(tnet)
links_b<-as.data.frame(cbind(as_edgelist(net.blsc),E(net.blsc)$weight))
links_s<-as.data.frame(cbind(as_edgelist(net.susc),E(net.susc)$weight))
links_w<-as.data.frame(cbind(as_edgelist(net.wwsc),E(net.wwsc)$weight))
links_b<-as.data.frame(sapply(links_b,as.numeric))
links_s<-as.data.frame(sapply(links_s,as.numeric))
links_w<-as.data.frame(sapply(links_w,as.numeric))
colnames(links_b)<-c("to","from","weight")
colnames(links_s)<-c("to","from","weight")
colnames(links_w)<-c("to","from","weight")

outdegree<-as.data.frame(degree_w(net=links, measure=c("degree","output","alpha"), alpha=0.5))
indegree<-as.data.frame(degree_w(net=links, measure=c("degree","output","alpha"), alpha=0.5,type="in"))
betweenness<- as.data.frame(betweenness_w(net=links,alpha=0.5))

out_b<-as.data.frame(degree_w(net=links_b, measure=c("degree","output","alpha"), alpha=0.5))
de<-c("88","0","0","0")
names(de)<-c("node","degree","output","alpha")
out_b<-rbind(out_b,de)
in_b<-as.data.frame(degree_w(net=links_b, measure=c("degree","output","alpha"), alpha=0.5,type="in"))
in_b<-rbind(in_b,de)
bet_b<- as.data.frame(betweenness_w(net=links_b,alpha=0.5))
df<-c("88","0")
names(df)<-c("node","betweenness")
bet_b<-rbind(bet_b,df)
out_s<-as.data.frame(degree_w(net=links_s, measure=c("degree","output","alpha"), alpha=0.5))
in_s<-as.data.frame(degree_w(net=links_s, measure=c("degree","output","alpha"), alpha=0.5,type="in"))
bet_s<- as.data.frame(betweenness_w(net=links_s,alpha=0.5))
out_w<-as.data.frame(degree_w(net=links_w, measure=c("degree","output","alpha"), alpha=0.5))
in_w<-as.data.frame(degree_w(net=links_w, measure=c("degree","output","alpha"), alpha=0.5,type="in"))
bet_w<- as.data.frame(betweenness_w(net=links_w,alpha=0.5))

# Export files for CONEFOR ------------------------------------------------

nodes_b<-nodes_sp[,1:2]
nodes_s<-nodes_sp[,c(1,4)]
nodes_w<-nodes_sp[,c(1,3)]

nodes_all<-nodes[,1:2]
links_all<-links
links_all$weight<-links$weight/sum(links$weight)
write.table(nodes_all, "nodes.txt", sep="\t",row.names = FALSE,col.names=FALSE)
write.table(links_all, "links.txt", sep="\t",row.names = FALSE,col.names=FALSE)

weights_b<-links_b$weight
links_b$weight<-weights_b/sum(weights_b)
write.table(nodes_b, "nodes_b.txt", sep="\t",row.names = FALSE,col.names=FALSE)
write.table(links_b, "links_b.txt", sep="\t",row.names = FALSE,col.names=FALSE)

weights_s<-links_s$weight
links_s$weight<-weights_s/sum(weights_s)
write.table(nodes_s, "nodes_s.txt", sep="\t",row.names = FALSE,col.names=FALSE)
write.table(links_s, "links_s.txt", sep="\t",row.names = FALSE,col.names=FALSE)

weights_w<-links_w$weight
links_w$weight<-weights_w/sum(weights_w)
write.table(nodes_w, "nodes_w.txt", sep="\t",row.names = FALSE,col.names=FALSE)
write.table(links_w, "links_w.txt", sep="\t",row.names = FALSE,col.names=FALSE)

# RUN ALL IN CONEFOR TO GET DPC VALUES:
# Choose the corresponding node/connection files for the full/species networks, select linkage -> Partial, 
# connection type -> Probabilities, probabilistic indices -> PC, mode -> Show deltas, Precision -> high,
# link importances -> Link removal, and hit RUN. After the run finishes, save the resulting node
# importance file (Results menu -> Node importances -> Save as .txt file) as 
# "node_importances_[WT CODE]", Type = Text file.

importance_all<-read.delim("node_importances_all.txt", header = TRUE, sep = "\t", dec = ".")
importance_b<-read.delim("node_importances_b.txt", header = TRUE, sep = "\t", dec = ".")
importance_s<-read.delim("node_importances_s.txt", header = TRUE, sep = "\t", dec = ".")
importance_w<-read.delim("node_importances_w.txt", header = TRUE, sep = "\t", dec = ".")

# Full centrality file

centralities<-as.data.frame(cbind(node=nodes$to,in_all=indegree$alpha,out_all=outdegree$alpha,bet_all=betweenness$betweenness,dPC_all=importance_all$dPC,
                                  in_b=in_b$alpha,out_b=out_b$alpha,bet_b=bet_b$betweenness,dPC_b=importance_b$dPC,
                                  in_s=in_s$alpha,out_s=out_s$alpha,bet_s=bet_s$betweenness,dPC_s=importance_s$dPC,
                                  in_w=in_w$alpha,out_w=out_w$alpha,bet_w=bet_w$betweenness,dPC_w=importance_w$dPC))
write.csv(centralities,"centralities.csv")

# Sensitivity analysis (use various weights) ------------------------------

nodes<-ddply(all_res,.(to),summarize,weight=sum(wt_ind),lon=mean(lon),lat=mean(lat))

nodes_ind<-ddply(all_res,.(to),summarize,weight=sum(wt_ind))
links_ind<-ddply(all_res,.(from,to),summarize,weight=sum(wt_ind))
links_ind<-na.omit(links_ind)
in_ind<-as.data.frame(degree_w(net=links_ind, measure=c("degree","output","alpha"), alpha=0.5))
out_ind<-as.data.frame(degree_w(net=links_ind, measure=c("degree","output","alpha"), alpha=0.5,type="in"))
bet_ind<-as.data.frame(betweenness_w(net=links_ind,alpha=0.5))
links_ind$weight<-links_ind$weight/max(links_ind$weight)
write.table(nodes_ind, "nodes_ind.txt", sep="\t",row.names = FALSE,col.names=FALSE)
write.table(links_ind, "links_ind.txt", sep="\t",row.names = FALSE,col.names=FALSE)

nodes_sp<-ddply(all_res,.(to),summarize,weight=sum(wt_sp))
links_sp<-ddply(all_res,.(from,to),summarize,weight=sum(wt_sp))
links_sp<-na.omit(links_sp)
in_sp<-as.data.frame(degree_w(net=links_sp, measure=c("degree","output","alpha"), alpha=0.5))
out_sp<-as.data.frame(degree_w(net=links_sp, measure=c("degree","output","alpha"), alpha=0.5,type="in"))
bet_sp<-as.data.frame(betweenness_w(net=links_sp,alpha=0.5))
links_sp$weight<-links_sp$weight/max(links_sp$weight)
write.table(nodes_sp, "nodes_sp.txt", sep="\t",row.names = FALSE,col.names=FALSE)
write.table(links_sp, "links_sp.txt", sep="\t",row.names = FALSE,col.names=FALSE)

nodes_ew<-ddply(all_res,.(to),summarize,weight=sum(wt_ew))
links_ew<-ddply(all_res,.(from,to),summarize,weight=sum(wt_ew))
links_ew<-na.omit(links_ew)
in_ew<-as.data.frame(degree_w(net=links_ew, measure=c("degree","output","alpha"), alpha=0.5))
out_ew<-as.data.frame(degree_w(net=links_ew, measure=c("degree","output","alpha"), alpha=0.5,type="in"))
bet_ew<-as.data.frame(betweenness_w(net=links_ew,alpha=0.5))
links_ew$weight<-links_ew$weight/max(links_ew$weight)
write.table(nodes_ew, "nodes_ew.txt", sep="\t",row.names = FALSE,col.names=FALSE)
write.table(links_ew, "links_ew.txt", sep="\t",row.names = FALSE,col.names=FALSE)

nodes_spew<-ddply(all_res,.(to),summarize,weight=sum(wt_ew))
links_spew<-ddply(all_res,.(from,to),summarize,weight=sum(wt_ew))
links_spew<-na.omit(links_spew)
in_spew<-as.data.frame(degree_w(net=links_spew, measure=c("degree","output","alpha"), alpha=0.5))
out_spew<-as.data.frame(degree_w(net=links_spew, measure=c("degree","output","alpha"), alpha=0.5,type="in"))
bet_spew<-as.data.frame(betweenness_w(net=links_spew,alpha=0.5))
links_spew$weight<-links_spew$weight/max(links_spew$weight)
write.table(nodes_spew, "nodes_spew.txt", sep="\t",row.names = FALSE,col.names=FALSE)
write.table(links_spew, "links_spew.txt", sep="\t",row.names = FALSE,col.names=FALSE)

nodes_indsp<-ddply(all_res,.(to),summarize,weight=sum(wt_indsp))
links_indsp<-ddply(all_res,.(from,to),summarize,weight=sum(wt_indsp))
links_indsp<-na.omit(links_indsp)
in_indsp<-as.data.frame(degree_w(net=links_indsp, measure=c("degree","output","alpha"), alpha=0.5))
out_indsp<-as.data.frame(degree_w(net=links_indsp, measure=c("degree","output","alpha"), alpha=0.5,type="in"))
bet_indsp<-as.data.frame(betweenness_w(net=links_indsp,alpha=0.5))
links_indsp$weight<-links_indsp$weight/max(links_indsp$weight)
write.table(nodes_indsp, "nodes_indsp.txt", sep="\t",row.names = FALSE,col.names=FALSE)
write.table(links_indsp, "links_indsp.txt", sep="\t",row.names = FALSE,col.names=FALSE)

nodes_indspew<-ddply(all_res,.(to),summarize,weight=sum(wt_indspew))
links_indspew<-ddply(all_res,.(from,to),summarize,weight=sum(wt_indspew))
links_indspew<-na.omit(links_indspew)
in_indspew<-as.data.frame(degree_w(net=links_indspew, measure=c("degree","output","alpha"), alpha=0.5))
out_indspew<-as.data.frame(degree_w(net=links_indspew, measure=c("degree","output","alpha"), alpha=0.5,type="in"))
bet_indspew<-as.data.frame(betweenness_w(net=links_indspew,alpha=0.5))
links_indspew$weight<-links_indspew$weight/max(links_indspew$weight)
write.table(nodes_indspew, "nodes_indspew.txt", sep="\t",row.names = FALSE,col.names=FALSE)
write.table(links_indspew, "links_indspew.txt", sep="\t",row.names = FALSE,col.names=FALSE)

nodes_cap<-ddply(all_res,.(to),summarize,weight=sum(wt_cap))
links_cap<-ddply(all_res,.(from,to),summarize,weight=sum(wt_cap))
links_cap<-na.omit(links_cap)
in_cap<-as.data.frame(degree_w(net=links_cap, measure=c("degree","output","alpha"), alpha=0.5))
out_cap<-as.data.frame(degree_w(net=links_cap, measure=c("degree","output","alpha"), alpha=0.5,type="in"))
bet_cap<-as.data.frame(betweenness_w(net=links_cap,alpha=0.5))
links_cap$weight<-links_cap$weight/max(links_cap$weight)
write.table(nodes_cap, "nodes_cap.txt", sep="\t",row.names = FALSE,col.names=FALSE)
write.table(links_cap, "links_cap.txt", sep="\t",row.names = FALSE,col.names=FALSE)

nodes_dur<-ddply(all_res,.(to),summarize,weight=sum(wt_dur))
links_dur<-ddply(all_res,.(from,to),summarize,weight=sum(wt_dur))
links_dur<-na.omit(links_dur)
in_dur<-as.data.frame(degree_w(net=links_dur, measure=c("degree","output","alpha"), alpha=0.5))
out_dur<-as.data.frame(degree_w(net=links_dur, measure=c("degree","output","alpha"), alpha=0.5,type="in"))
bet_dur<-as.data.frame(betweenness_w(net=links_dur,alpha=0.5))
links_dur$weight<-links_dur$weight/max(links_dur$weight)
write.table(nodes_dur, "nodes_dur.txt", sep="\t",row.names = FALSE,col.names=FALSE)
write.table(links_dur, "links_dur.txt", sep="\t",row.names = FALSE,col.names=FALSE)

# RUN ALL IN CONEFOR TO GET DPC VALUES:
# Choose the corresponding node/connection files for each weight, select linkage -> Partial, 
# connection type -> Probabilities, probabilistic indices -> PC, mode -> Show deltas, Precision -> high,
# link importances -> Link removal, and hit RUN. After the run finishes, save the resulting node
# importance file (Results menu -> Node importances -> Save as .txt file) as 
# "node_importances_[WT CODE]", Type = Text file.

importance_cap<-read.delim("node_importances_cap.txt", header = TRUE, sep = "\t", dec = ".")
importance_dur<-read.delim("node_importances_dur.txt", header = TRUE, sep = "\t", dec = ".")
importance_ew<-read.delim("node_importances_ew.txt", header = TRUE, sep = "\t", dec = ".")
importance_sp<-read.delim("node_importances_sp.txt", header = TRUE, sep = "\t", dec = ".")
importance_ind<-read.delim("node_importances_ind.txt", header = TRUE, sep = "\t", dec = ".")
importance_indsp<-read.delim("node_importances_indsp.txt", header = TRUE, sep = "\t", dec = ".")
importance_indspew<-read.delim("node_importances_indspew.txt", header = TRUE, sep = "\t", dec = ".")
importance_spew<-read.delim("node_importances_spew.txt", header = TRUE, sep = "\t", dec = ".")

sensitivity_in<-as.data.frame(cbind(node=nodes$to,ind=in_ind$alpha,sp=in_sp$alpha,ew=in_ew$alpha,cap=in_cap$alpha,dur=in_dur$alpha,indsp=in_indsp$alpha,spew=in_spew$alpha,indspew=in_indspew$alpha))
sensitivity_out<-as.data.frame(cbind(node=nodes$to,ind=out_ind$alpha,sp=out_sp$alpha,ew=out_ew$alpha,cap=out_cap$alpha,dur=out_dur$alpha,indsp=out_indsp$alpha,spew=out_spew$alpha,indspew=out_indspew$alpha))
sensitivity_bet<-as.data.frame(cbind(node=nodes$to,ind=bet_ind$betweenness,sp=bet_sp$betweenness,ew=bet_ew$betweenness,cap=bet_cap$betweenness,dur=bet_dur$betweenness,indsp=bet_indsp$betweenness,spew=bet_spew$betweenness,indspew=bet_indspew$betweenness))
sensitivity_dPC<-as.data.frame(cbind(node=nodes$to,ind=importance_ind$dPC,sp=importance_sp$dPC,ew=importance_ew$dPC,cap=importance_cap$dPC,dur=importance_dur$dPC,indsp=importance_indsp$dPC,spew=importance_spew$dPC,indspew=importance_indspew$dPC))

sensitivity<-as.data.frame(cbind(node=nodes$to,in_ind=in_ind$alpha,in_sp=in_sp$alpha,in_ew=in_ew$alpha,in_cap=in_cap$alpha,in_dur=in_dur$alpha,in_indsp=in_indsp$alpha,in_spew=in_spew$alpha,in_indspew=in_indspew$alpha,
                                 out_ind=out_ind$alpha,out_sp=out_sp$alpha,out_ew=out_ew$alpha,out_cap=out_cap$alpha,out_dur=out_dur$alpha,out_indsp=out_indsp$alpha,out_spew=out_spew$alpha,out_indspew=out_indspew$alpha,
                                 bet_ind=bet_ind$betweenness,bet_sp=bet_sp$betweenness,bet_ew=bet_ew$betweenness,bet_cap=bet_cap$betweenness,bet_dur=bet_dur$betweenness,bet_indsp=bet_indsp$betweenness,bet_spew=bet_spew$betweenness,bet_indspew=bet_indspew$betweenness,
                                 importance_ind=importance_ind$dPC,importance_sp=importance_sp$dPC,importance_ew=importance_ew$dPC,importance_cap=importance_cap$dPC,importance_dur=importance_dur$dPC,importance_indsp=importance_indsp$dPC,importance_spew=importance_spew$dPC,importance_indspew=importance_indspew$dPC))
write.csv(sensitivity,"sensitivity.csv")

# Compare centrality values among weights

library(lmerTest)

sensitivity_in<-sensitivity_in %>% gather(type, value, -c(node))
sensitivity_out<-sensitivity_out %>% gather(type, value, -c(node))
sensitivity_bet<-sensitivity_bet %>% gather(type, value, -c(node))
sensitivity_dPC<-sensitivity_dPC %>% gather(type, value, -c(node))

in_lm<-lmer(value~type+(1|node),data=sensitivity_in)
out_lm<-lmer(value~type+(1|node),data=sensitivity_out)
bet_lm<-lmer(value~type+(1|node),data=sensitivity_bet)
dPC_lm<-lmer(value~type+(1|node),data=sensitivity_dPC)

summary(in_lm)
summary(out_lm)
summary(bet_lm)
summary(dPC_lm)

# Map centralities --------------------------------------------------------

# If needed, read in exported files from previous steps:
#centralities<-read.csv("centralities.csv",header=TRUE)
#sensitivity<-read.csv("sensitivity.csv",header=TRUE)

library(maps)
library(mapdata)
library(sp)
library(rgeos)
library(raster)
library(rgdal)
library(ggplot2)
library(geosphere)
library(colorspace)
library(viridis)

centralities<-as.data.frame(sapply(centralities,as.numeric))
centralities$diff_bet_b<-centralities$bet_b-centralities$bet_all
centralities$diff_dPC_b<-centralities$dPC_b-centralities$dPC_all
centralities$diff_bet_s<-centralities$bet_s-centralities$bet_all
centralities$diff_dPC_s<-centralities$dPC_s-centralities$dPC_all
centralities$diff_bet_w<-centralities$bet_w-centralities$bet_all
centralities$diff_dPC_w<-centralities$dPC_w-centralities$dPC_all

g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$in_all,alpha=centralities$in_all),pch=21,color="black",
             size=nodes$weight/10)+scale_fill_gradientn(colors=plasma(88),name="Indegree")+coord_sf(expand=FALSE)
ggsave("in_all.png")
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$out_all,alpha=centralities$out_all),pch=21,color="black",
             size=nodes$weight/10)+scale_fill_gradientn(colors=plasma(88),name="Outdegree")+coord_sf(expand=FALSE)
ggsave("out_all.png")
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$bet_all,alpha=centralities$bet_all),
             pch=21,color="black",size=nodes$weight/10)+scale_fill_gradientn(colors=plasma(88),name="Betweenness")+coord_sf(expand=FALSE)
ggsave("betweenness_all.png")
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$dPC_all,alpha=centralities$dPC_all),pch=21,color="black",
             size=nodes$weight/10)+scale_fill_gradientn(colors=plasma(88),name="dPC")+coord_sf(expand=FALSE)
ggsave("dPC_all.png")

g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$in_b,alpha=centralities$in_b),pch=21,color="black",
             size=nodes_b$weight.BLSC/10)+scale_fill_gradientn(colors=plasma(88),name="BLSC indegree")+coord_sf(expand=FALSE)
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$out_b,alpha=centralities$out_b),pch=21,color="black",
             size=nodes_b$weight.BLSC/10)+scale_fill_gradientn(colors=plasma(88),name="BLSC outdegree")+coord_sf(expand=FALSE)
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$bet_b,alpha=centralities$bet_b),pch=21,color="black",
             size=nodes_b$weight.BLSC/10)+scale_fill_gradientn(colors=plasma(88),name="BLSC betweenness")+coord_sf(expand=FALSE)
ggsave("betweenness_blsc.png")
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$dPC_b,alpha=centralities$dPC_b),pch=21,color="black",
             size=nodes_b$weight.BLSC/10)+scale_fill_gradientn(colors=plasma(88),name="BLSC dPC")+coord_sf(expand=FALSE)
ggsave("dPC_blsc.png")
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$diff_bet_b),pch=21,color="black",
             size=nodes_b$weight.BLSC/10,alpha=0.9)+scale_fill_gradientn(colors=diverge_hsv(88,h=c(230,1)),name="BLSC difference \nin betweenness")+coord_sf(expand=FALSE)
ggsave("betweenness_blsc_diff.png")
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$diff_dPC_b),pch=21,color="black",
             size=nodes_b$weight.BLSC/10,alpha=0.9)+scale_fill_gradientn(colors=diverge_hsv(88,h=c(230,1)),name="BLSC difference \nin dPC")+coord_sf(expand=FALSE)
ggsave("dPC_blsc_diff.png")

g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$in_s,alpha=centralities$in_s),pch=21,color="black",
              size=nodes_s$weight.SUSC/10)+scale_fill_gradientn(colors=plasma(88),name="SUSC indegree")+coord_sf(expand=FALSE)
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$out_s,alpha=centralities$out_s),pch=21,color="black",
             size=nodes_s$weight.SUSC/10)+scale_fill_gradientn(colors=plasma(88),name="SUSC outdegree")+coord_sf(expand=FALSE)
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$bet_s,alpha=centralities$bet_s),pch=21,color="black",
             size=nodes_s$weight.SUSC/10)+scale_fill_gradientn(colors=plasma(88),name="SUSC betweenness")+coord_sf(expand=FALSE)
ggsave("betweenness_susc.png")
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$dPC_s,alpha=centralities$dPC_s),pch=21,color="black",
             size=nodes_s$weight.SUSC/10)+scale_fill_gradientn(colors=plasma(88),name="SUSC dPC")+coord_sf(expand=FALSE)
ggsave("dPC_susc.png")
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$diff_bet_s),pch=21,color="black",
             size=nodes_s$weight.SUSC/10,alpha=0.9)+scale_fill_gradientn(colors=diverge_hsv(88,h=c(230,1)),name="SUSC difference \nin betweenness")+coord_sf(expand=FALSE)
ggsave("betweenness_susc_diff.png")
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$diff_dPC_s),pch=21,color="black",
             size=nodes_s$weight.SUSC/10,alpha=0.9)+scale_fill_gradientn(colors=diverge_hsv(88,h=c(230,1)),name="SUSC difference \nin dPC")+coord_sf(expand=FALSE)
ggsave("dPC_susc_diff.png")

g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$in_w,alpha=centralities$in_w),pch=21,color="black",
             size=nodes_w$weight.WWSC/10)+scale_fill_gradientn(colors=plasma(88),name="WWSC indegree")+coord_sf(expand=FALSE)
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$out_w,alpha=centralities$out_w),pch=21,color="black",
             size=nodes_w$weight.WWSC/10)+scale_fill_gradientn(colors=plasma(88),name="WWSC outdegree")+coord_sf(expand=FALSE)
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$bet_w,alpha=centralities$bet_w),pch=21,color="black",
             size=nodes_w$weight.WWSC/10)+scale_fill_gradientn(colors=plasma(88),name="WWSC betweenness")+coord_sf(expand=FALSE)
ggsave("betweenness_wwsc.png")
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$dPC_w,alpha=centralities$dPC_w),pch=21,color="black",
             size=nodes_w$weight.WWSC/10)+scale_fill_gradientn(colors=plasma(88),name="WWSC dPC")+coord_sf(expand=FALSE)
ggsave("dPC_wwsc.png")
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$diff_bet_w),pch=21,color="black",
             size=nodes_w$weight.WWSC/10,alpha=0.9)+scale_fill_gradientn(colors=diverge_hsv(88,h=c(230,1)),name="WWSC difference \nin betweenness")+coord_sf(expand=FALSE)
ggsave("betweenness_wwsc_diff.png")
g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=centralities$diff_dPC_w),pch=21,color="black",
             size=nodes_w$weight.WWSC/10,alpha=0.9)+scale_fill_gradientn(colors=diverge_hsv(88,h=c(230,1)),name="WWSC difference \nin dPC")+coord_sf(expand=FALSE)
ggsave("dPC_wwsc_diff.png")

net_spew <- graph_from_data_frame(d=links, vertices=nodes_spew, directed=T)
net_spew <- igraph::simplify(net_spew, remove.multiple = F, remove.loops = T)
lines_spew<-lines(net_spew,coordinates)
points_spew<-hubs(net_spew,coordinates)

nodes_seaspew<-ddply(all_res,.(to,species,season,ew),summarize,weight=sum(wt_ew))
nodes_seaspew<-reshape(data=nodes_seaspew,v.names="weight",timevar="to",idvar=c("species","season","ew"),direction="wide")
seaspew<-paste(nodes_seaspew$species,nodes_seaspew$ew,nodes_seaspew$season,sep="_")
nodes_seaspew<-nodes_seaspew[,-(1:3)]
nodes_seaspew<-t(as.matrix(nodes_seaspew))
nodes_seaspew<-as.data.frame(nodes_seaspew)
colnames(nodes_seaspew)<-seaspew
rownames(nodes_seaspew)<-c(1:88)
nodes_seaspew<-nodes_seaspew[,order(names(nodes_seaspew))]
nodes_seaspew[is.na(nodes_seaspew)] <- 0
nodes_seaspew<-nodes_seaspew[,-(1:8)]

nodes_seaspew<-as.data.frame(sapply(nodes_seaspew,as.numeric))
stage_s_e<-nodes_seaspew[,1:4] 
stage_s_w<-nodes_seaspew[,5:8] 
stage_w_e<-nodes_seaspew[,9:12] 
stage_w_w<-nodes_seaspew[,13:16] 

stage_s_e<-add(stage_s_e,4)
stage_s_w<-add(stage_s_w,4)
stage_w_e<-add(stage_w_e,4)
stage_w_w<-add(stage_w_w,4)
stage_s_e<-t(as.matrix(stage_s_e))
stage_s_w<-t(as.matrix(stage_s_w))
stage_w_e<-t(as.matrix(stage_w_e))
stage_w_w<-t(as.matrix(stage_w_w))
stage_s_e<-split(stage_s_e, rep(1:ncol(stage_s_e), each = nrow(stage_s_e)))
stage_s_w<-split(stage_s_w, rep(1:ncol(stage_s_w), each = nrow(stage_s_w)))
stage_w_e<-split(stage_w_e, rep(1:ncol(stage_w_e), each = nrow(stage_w_e)))
stage_w_w<-split(stage_w_w, rep(1:ncol(stage_w_w), each = nrow(stage_w_w)))

points_spew$community<-clp$membership
maps_s_e<-maps(points_spew,stage_s_e)
maps_s_w<-maps(points_spew,stage_s_w)
maps_w_e<-maps(points_spew,stage_w_e)
maps_w_w<-maps(points_spew,stage_w_w)

g+geom_sf(data=lines.all,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight.SUSC.east*15500), data=maps_s_e,
                  cols=c("W","S","B","F"),alpha=0.9)+coord_sf(xlim = c(-2500000, 1500000), ylim = c(3000000, 5000000), expand = FALSE)+
  scale_fill_manual(values=colrs_st3,name = "Season", labels = c("Winter", "Spring","Breeding","Fall"))
g+geom_sf(data=lines.all,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight.SUSC.west*6500), data=maps_s_w,
                  cols=c("W","S","B","F"),alpha=0.9)+coord_sf(xlim = c(-2500000, 1500000), ylim = c(3000000, 5000000), expand = FALSE)+
  scale_fill_manual(values=colrs_st3,name = "Season", labels = c("Winter", "Spring","Breeding","Fall"))
g+geom_sf(data=lines.all,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight.WWSC.east*9500), data=maps_w_e,
                  cols=c("W","S","B","F"),alpha=0.9)+coord_sf(xlim = c(-2500000, 1500000), ylim = c(3000000, 5000000), expand = FALSE)+
  scale_fill_manual(values=colrs_st3,name = "Season", labels = c("Winter", "Spring","Breeding","Fall"))
g+geom_sf(data=lines.all,aes(size=V3),color='black',alpha=0.6)+scale_size(range=c(0,1))+
  geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight.WWSC.west*4500), data=maps_w_w,
                  cols=c("W","S","B","F"),alpha=0.9)+coord_sf(xlim = c(-2500000, 1500000), ylim = c(3000000, 5000000), expand = FALSE)+
  scale_fill_manual(values=colrs_st3,name = "Season", labels = c("Winter", "Spring","Breeding","Fall"))

maps_s_w$weight.SUSC<-maps_s_w$weight.SUSC.east+maps_s_w$weight.SUSC.west
maps_w_w$weight.WWSC<-maps_w_w$weight.WWSC.east+maps_w_w$weight.WWSC.west
maps_s_overlap<-maps_s_w[c(20,33:34,37,39),]
maps_w_overlap<-maps_w_w[c(21,24,26:27,35:37,40,43:44),]
g+geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight.SUSC*6500), data=maps_s_w,
                  cols=c("weight.SUSC.east","weight.SUSC.west"),alpha=0.9)+coord_sf(xlim = c(-1700000, 500000), ylim = c(3800000, 4800000), expand = FALSE)+
  scale_fill_manual(values=c("white","grey80"),name = "Region", labels = c("East","West"))
g+geom_scatterpie(aes(x=lon, y=lat,group=name,r=weight.WWSC*6500), data=maps_w_w,
                  cols=c("weight.WWSC.east","weight.WWSC.west"),alpha=0.9)+coord_sf(xlim = c(-2500000, 1500000), ylim = c(3400000, 5500000), expand = FALSE)+
  scale_fill_manual(values=c("white","grey80"),name = "Region", labels = c("East","West"))

in_h<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$in_dur,alpha=scaled.sensitivity$in_dur),pch=21,color="black",size=nodes_dur$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Indegree")+coord_sf(expand=FALSE)
in_e<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$in_cap,alpha=scaled.sensitivity$in_cap),pch=21,color="black",size=nodes_cap$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Indegree")+coord_sf(expand=FALSE)
in_b<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$in_sp,alpha=scaled.sensitivity$in_sp),pch=21,color="black",size=nodes_sp$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Indegree")+coord_sf(expand=FALSE)
in_d<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$in_ew,alpha=scaled.sensitivity$in_ew),pch=21,color="black",size=nodes_ew$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Indegree")+coord_sf(expand=FALSE)
in_c<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$in_ind,alpha=scaled.sensitivity$in_ind),pch=21,color="black",size=nodes_ind$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Indegree")+coord_sf(expand=FALSE)
in_f<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$in_indsp,alpha=scaled.sensitivity$in_indsp),pch=21,color="black",size=nodes_indsp$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Indegree")+coord_sf(expand=FALSE)
in_g<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$in_indspew,alpha=scaled.sensitivity$in_indspew),pch=21,color="black",size=nodes_indspew$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Indegree")+coord_sf(expand=FALSE)
in_a<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$in_spew,alpha=scaled.sensitivity$in_spew),pch=21,color="black",size=nodes_spew$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Indegree")+coord_sf(expand=FALSE)

out_h<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$out_dur,alpha=scaled.sensitivity$out_dur),pch=21,color="black",size=nodes_dur$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Outdegree")+coord_sf(expand=FALSE)
out_e<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$out_cap,alpha=scaled.sensitivity$out_cap),pch=21,color="black",size=nodes_cap$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Outdegree")+coord_sf(expand=FALSE)
out_b<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$out_sp,alpha=scaled.sensitivity$out_sp),pch=21,color="black",size=nodes_sp$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Outdegree")+coord_sf(expand=FALSE)
out_d<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$out_ew,alpha=scaled.sensitivity$out_ew),pch=21,color="black",size=nodes_ew$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Outdegree")+coord_sf(expand=FALSE)
out_c<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$out_ind,alpha=scaled.sensitivity$out_ind),pch=21,color="black",size=nodes_ind$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Outdegree")+coord_sf(expand=FALSE)
out_f<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$out_indsp,alpha=scaled.sensitivity$out_indsp),pch=21,color="black",size=nodes_indsp$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Outdegree")+coord_sf(expand=FALSE)
out_g<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$out_indspew,alpha=scaled.sensitivity$out_indspew),pch=21,color="black",size=nodes_indspew$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Outdegree")+coord_sf(expand=FALSE)
out_a<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$out_spew,alpha=scaled.sensitivity$out_spew),pch=21,color="black",size=nodes_spew$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Outdegree")+coord_sf(expand=FALSE)

bet_h<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$bet_dur,alpha=scaled.sensitivity$bet_dur),pch=21,color="black",size=nodes_dur$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Betweenness")+coord_sf(expand=FALSE)
bet_e<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$bet_cap,alpha=scaled.sensitivity$bet_cap),pch=21,color="black",size=nodes_cap$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Betweenness")+coord_sf(expand=FALSE)
bet_b<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$bet_sp,alpha=scaled.sensitivity$bet_sp),pch=21,color="black",size=nodes_sp$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Betweenness")+coord_sf(expand=FALSE)
bet_d<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$bet_ew,alpha=scaled.sensitivity$bet_ew),pch=21,color="black",size=nodes_ew$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Betweenness")+coord_sf(expand=FALSE)
bet_c<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$bet_ind,alpha=scaled.sensitivity$bet_ind),pch=21,color="black",size=nodes_ind$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Betweenness")+coord_sf(expand=FALSE)
bet_f<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$bet_indsp,alpha=scaled.sensitivity$bet_indsp),pch=21,color="black",size=nodes_indsp$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Betweenness")+coord_sf(expand=FALSE)
bet_g<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$bet_indspew,alpha=scaled.sensitivity$bet_indspew),pch=21,color="black",size=nodes_indspew$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Betweenness")+coord_sf(expand=FALSE)
bet_a<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$bet_spew,alpha=scaled.sensitivity$bet_spew),pch=21,color="black",size=nodes_spew$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="Betweenness")+coord_sf(expand=FALSE)

dpc_h<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$importance_dur,alpha=scaled.sensitivity$importance_dur),pch=21,color="black",size=nodes_dur$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="dPC")+coord_sf(expand=FALSE)
dpc_e<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$importance_cap,alpha=scaled.sensitivity$importance_cap),pch=21,color="black",size=nodes_cap$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="dPC")+coord_sf(expand=FALSE)
dpc_b<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$importance_sp,alpha=scaled.sensitivity$importance_sp),pch=21,color="black",size=nodes_sp$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="dPC")+coord_sf(expand=FALSE)
dpc_d<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$importance_ew,alpha=scaled.sensitivity$importance_ew),pch=21,color="black",size=nodes_ew$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="dPC")+coord_sf(expand=FALSE)
dpc_c<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$importance_ind,alpha=scaled.sensitivity$importance_ind),pch=21,color="black",size=nodes_ind$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="dPC")+coord_sf(expand=FALSE)
dpc_f<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$importance_indsp,alpha=scaled.sensitivity$importance_indsp),pch=21,color="black",size=nodes_indsp$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="dPC")+coord_sf(expand=FALSE)
dpc_g<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$importance_indspew,alpha=scaled.sensitivity$importance_indspew),pch=21,color="black",size=nodes_indspew$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="dPC")+coord_sf(expand=FALSE)
dpc_a<-g+geom_point(aes(x=maps.all$lon,y=maps.all$lat,fill=scaled.sensitivity$importance_spew,alpha=scaled.sensitivity$importance_spew),pch=21,color="black",size=nodes_spew$weight/10)+
  scale_fill_gradientn(colors=plasma(88),name="dPC")+coord_sf(expand=FALSE)

row1<-plot_grid(in_a+theme(legend.position="none")+ggtitle("Sp + Region"),in_b+theme(legend.position="none")+ggtitle("Sp"),in_c+theme(legend.position="none")+ggtitle("Ind"),
                in_d+theme(legend.position="none")+ggtitle("Region"),in_e+theme(legend.position="none")+ggtitle("Cap ite"),in_f+theme(legend.position="none")+ggtitle("Ind+Sp"),
                in_g+theme(legend.position="none")+ggtitle("Ind+Sp+Reg"),in_h+theme(legend.position="none")+ggtitle("Duration"),nrow=1)
row2<-plot_grid(out_a+theme(legend.position="none"),out_b+theme(legend.position="none"),out_c+theme(legend.position="none"),
                out_d+theme(legend.position="none"),out_e+theme(legend.position="none"),out_f+theme(legend.position="none"),
                out_g+theme(legend.position="none"),out_h+theme(legend.position="none"),nrow=1)
row3<-plot_grid(bet_a+theme(legend.position="none"),bet_b+theme(legend.position="none"),bet_c+theme(legend.position="none"),
                bet_d+theme(legend.position="none"),bet_e+theme(legend.position="none"),bet_f+theme(legend.position="none"),
                bet_g+theme(legend.position="none"),bet_h+theme(legend.position="none"),nrow=1)
row4<-plot_grid(dpc_a+theme(legend.position="none"),dpc_b+theme(legend.position="none"),dpc_c+theme(legend.position="none"),
                dpc_d+theme(legend.position="none"),dpc_e+theme(legend.position="none"),dpc_f+theme(legend.position="none"),
                dpc_g+theme(legend.position="none"),dpc_h+theme(legend.position="none"),nrow=1)
plot_grid(row1,row2,row3,row4,nrow=4,rel_heights=c(1.1,1,1,1))
