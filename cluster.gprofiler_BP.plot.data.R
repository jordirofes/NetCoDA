
warn <- NULL

pval.up<-matrix(1, nrow = nrow(gp.matrix2), ncol = 3)
colnames(pval.up) <- c("pval.up.module.prot", "pval.up.go.prot", "pval.up.mod.go")

pval.down<-matrix(1, nrow = nrow(gp.matrix2), ncol = 3)
colnames(pval.down) <- c("pval.down.module.prot", "pval.down.go.prot", "pval.down.mod.go")

coverage.module <- matrix(, nrow = nrow(gp.matrix2), ncol = 1)
coverage.go <- matrix(, nrow = nrow(gp.matrix2), ncol = 1)

# Detect proteins 
warn.go <- NULL
not.present.go <- NULL

for (i in 1:nrow(gp.matrix2)){
  #### ####  
  go.term <- gp.matrix2$term.name[i]
  go.id.sel <- gp.matrix2$term.id[i]
  
  clust.name.sel<-gp.matrix2$module.name[i]
  clust.prot <- cluster.res$Uniprot.ID[which(as.character(cluster.res$Cluster.name) == clust.name.sel)]
  
  stat.res<-gp.matrix2$sig[i]
  #### new ####
  detect.prot<-prot.go$uniprot[grep(pattern = go.id.sel, 
                                    x = prot.go$prot.go.anc)]
  
  
  clust.go.prot<-gp.domain$intersection[which(gp.domain$term.id == go.id.sel )]
  clust.go.prot<-unlist(strsplit(x= clust.go.prot, split=","))
  
  if (length(setdiff(clust.go.prot, detect.prot))>0){
    warn.go <- c(warn.go, i)
    diff.prot <- setdiff(clust.go.prot, detect.prot)
    not.present.go <- rbind(not.present.go, c(go.term, go.id.sel, clust.name.sel,
                                              (1-(length(diff.prot)/length(clust.go.prot)))))
  }
  
  detect.prot<-unique(c(detect.prot, clust.go.prot))
  #
  clust.go.prot<-gp.domain$intersection[which(gp.domain$term.name == go.term &
                                                gp.domain$cluster.name == clust.name.sel)]
  clust.go.prot<-unlist(strsplit(x= clust.go.prot, split=","))
  #
  coverage.module[i, 1] <- length(intersect(clust.go.prot, clust.prot))/length(clust.prot)
  coverage.go[i, 1] <- length(intersect(clust.go.prot, detect.prot))/length(detect.prot)
  #
  
  if (length(setdiff(clust.go.prot, detect.prot))>0){
    warn.go <- c(warn.go, i)
    diff.prot <- setdiff(clust.go.prot, detect.prot)
    not.present.go <- rbind(not.present.go, c(go.term, go.id.sel, clust.name.sel,
                                              (length(diff.prot)/length(clust.go.prot)*100)))
  }
  #### ####    
  #### Plot data ####    
  plot.data <- rbind(cbind(rep(c("module.go.prot"), times=length(clust.go.prot)),
                           clust.go.prot, mydata[clust.go.prot,"H25.N5"]),
                     cbind(rep(c("module.prot"), times = length(clust.prot)),
                           clust.prot, mydata[clust.prot, "H25.N5"]),
                     cbind(rep("GO.detected.prot", times= length(detect.prot)),
                           detect.prot, mydata[detect.prot,"H25.N5"]),
                     cbind(rep("all.prot", times = nrow(mydata)),
                           rownames(mydata), mydata[, "H25.N5"]))
  
  plot.data<-as.data.frame(plot.data)
  colnames(plot.data)<-c("prot.type", "uniprot", "FC")
  
  plot.data$uniprot<-as.character(plot.data$uniprot)
  plot.data$FC<-as.numeric(as.character(plot.data$FC))
  #violin.order<-factor(plot.data$prot.type, levels = unique(plot.data$prot.type))
  violin.order<-factor(plot.data$prot.type, levels = c("module.prot", "module.go.prot", "GO.detected.prot", "all.prot"))
  
  plot.data$present.in.module<-"NOT.present.in.module"
  
  for (k in 1:length(clust.go.prot)){
    plot.data$present.in.module[which(plot.data$uniprot==clust.go.prot[k])]<-"present.in.module"
  }
  
  ind.no.go.module.prot <- which(plot.data$prot.type == "module.prot" &
                                   plot.data$present.in.module == "NOT.present.in.module")
  
  plot.data$present.in.module[ind.no.go.module.prot] <- "no.go.module.prot"
  
  dir.plot<-"C:/Users/miri/Desktop/Doctorat 2013/EXPERIMENTAL WORK/RETINOPATIA DIABETICA/ARPE 19_cells/Proteomics/Aloy_DB/plots/seeslab/sbm.module.violin.density/"
  go.file.name <- unlist(strsplit(x = go.id.sel, split = ":"))[2]
  #go.file.name <- paste(c("GO", go.file.name), collapse = ".")
  go.file.name <- paste(c("module", gp.matrix2$module.name[i] ,"GO", go.file.name), collapse = ".")
  #tiff(filename = paste(c(dir.plot, paste(c(stat.res, ".", go.file.name), collapse = ""),
  #                        ".tiff"), collapse = ""),height = 500, width = 500*1.7)
  
  tiff(filename = paste(c(dir.plot, go.file.name,".tiff"), 
                        collapse = ""),height = 500, width = 500*1.7)

  
  mean.detect <- mean(mydata[detect.prot, "H25.N5"])
  mean.module <- mean(cluster.res$log_mean_H25.N5[which(cluster.res$Cluster.name == clust.name.sel)])
  mean.module.go <-mean(mydata[clust.go.prot, "H25.N5"])
  mean.all.prot <- mean(mydata[, "H25.N5"])
  
  p <- ggplot(plot.data, aes(violin.order, FC, color = prot.type))
  p1<- p + geom_violin(trim = FALSE)+
    #geom_jitter(height = 0, aes(violin.order, FC, color=factor(present.in.module)))+
    geom_jitter(height = 0, aes(violin.order, FC))+
    # scale_colour_manual(values = c("present.in.module" = "blue",
    #                                "no.go.module.prot" = "red",
    #                                "NOT.present.in.module" = "gray"))+

    geom_hline(aes(yintercept=0), color="black")+
    ylab("log2(FC)") +
    theme(legend.position = "none",
          panel.background = element_rect(fill = 'white', colour = 'black'))
  
  
  plot.data2 <- plot.data[which(plot.data$prot.type == "module.go.prot" | 
                                plot.data$prot.type == "all.prot" |
                                plot.data$prot.type == "GO.detected.prot"),]
  
  violin.order2 <- factor(plot.data2$prot.type, levels = c("module.go.prot",
                                                           "GO.detected.prot",
                                                           "all.prot"))
  
  p2<-ggplot(plot.data2, aes(FC, colour = violin.order2)) +
    #p2<-ggplot(plot.data, aes(FC, colour = violin.order)) +
    scale_colour_manual(values = c("module.go.prot" = "blue",
                                   "GO.detected.prot" = "green",
                                   "all.prot" = "red"))+
    geom_density() +
    geom_vline(xintercept = mean.detect, color= "green")+
    geom_vline(xintercept = mean.module.go, color= "blue")+
    #geom_vline(xintercept = mean.module, color= "red")+
    geom_vline(xintercept = mean.all.prot, color= "red")+
    xlab("log2(FC)")+ 
    coord_flip()+
    theme_bw()
  
  grid.arrange(p1, p2, ncol=2, nrow =1, top = paste(c(stat.res, ": ", go.term), collapse = ""))
  
  dev.off()
  #### ####      
  # Compare FC module to random FC by different ways:
  #  source("C:/Users/miri/Desktop/Doctorat 2013/EXPERIMENTAL WORK/RETINOPATIA DIABETICA/ARPE 19_cells/Proteomics/Aloy_DB/scripts/do.modules.for.randomization.r")
  
  # 1) Compare if proteins associated to one GO thar are in a topological module show dysregulation comparing to random
  # FC from all detected proteins having the one GO associated
  # 2) Compare if proteins associated to one GO that are in a topological module show dysregulation comparing to random
  # FC from all the proteins from this module.
  # 3)  Compare module proteins for one GO versus all detected proteins ####
  
  # #### 1)  Compare  module proteins for one GO versus all proteins associated to that GO ####
  # #if (ratio.go[i, 1] <= 1){
  # if (coverage.go[i, 1] == 1 | coverage.go[i, 1] == "NaN"){
  #   # Up:
  #   pval.up[i, "pval.up.go.prot"]<-1
  #   # Down:
  #   pval.down[i, "pval.down.go.prot"]<-1
  #   
  # }else{
  #   
  #   random.modules<-do.modules.for.randomization(vector.id=length(detect.prot),
  #                                                module.size=length(clust.go.prot),
  #                                                random.times=1000,
  #                                                observed.data = mydata[detect.prot,])
  #   
  #   rand.mean.module<-NULL
  #   for (j in 1:length(random.modules)){
  #     rand.mean.module<-c(rand.mean.module, mean(random.modules[[j]]["H25.N5"][,1]))
  #   }
  #   
  #   # Applying statistics
  #   obs.mean.module<-mean(mydata[clust.go.prot,"H25.N5"])
  #   # Up:
  #   res.pnorm<-pnorm(obs.mean.module, mean = mean(rand.mean.module),
  #                    sd = sd(rand.mean.module), lower.tail = FALSE, log.p = FALSE)
  #   pval.up[i, "pval.up.go.prot"]<-res.pnorm
  #   # Down:
  #   pval.down[i, "pval.down.go.prot"]<-1-res.pnorm
  #   
  # }
  # #### ####
  # #### 2)  Compare module proteins for one GO versus all proteins of this module ####
  # #if (ratio.module[i, 1] <= 1){
  # if (coverage.module[i, 1] == 1){
  #   # Up:
  #   pval.up[i, "pval.up.module.prot"]<-1
  #   # Down:
  #   pval.down[i, "pval.down.module.prot"]<-1
  #   
  # }else{
  #   
  #   random.modules<-do.modules.for.randomization(vector.id=length(clust.prot),
  #                                                module.size=length(clust.go.prot),
  #                                                random.times=1000,
  #                                                observed.data = mydata[clust.prot,])
  #   
  #   rand.mean.module<-NULL
  #   for (j in 1:length(random.modules)){
  #     rand.mean.module<-c(rand.mean.module, mean(random.modules[[j]]["H25.N5"][,1]))
  #   }
  #   
  #   # Applying statistics
  #   obs.mean.module<-mean(mydata[clust.go.prot,"H25.N5"])
  #   # Up:
  #   res.pnorm<-pnorm(obs.mean.module, mean = mean(rand.mean.module),
  #                    sd = sd(rand.mean.module), lower.tail = FALSE, log.p = FALSE)
  #   pval.up[i, "pval.up.module.prot"]<-res.pnorm
  #   # Down:
  #   pval.down[i, "pval.down.module.prot"]<-1-res.pnorm
  # }
  # #### ####
  # #### 3)  Compare module proteins for one GO versus all detected proteins ####
  # 
  # random.modules<-do.modules.for.randomization(vector.id=nrow(mydata),
  #                                              module.size=length(clust.go.prot),
  #                                              random.times=1000,
  #                                              observed.data = mydata)
  # 
  # rand.mean.module<-NULL
  # for (j in 1:length(random.modules)){
  #   rand.mean.module<-c(rand.mean.module, mean(random.modules[[j]]["H25.N5"][,1]))
  # }
  # 
  # # Applying statistics
  # obs.mean.module<-mean(mydata[clust.go.prot,"H25.N5"])
  # # Up:
  # res.pnorm<-pnorm(obs.mean.module, mean = mean(rand.mean.module),
  #                  sd = sd(rand.mean.module), lower.tail = FALSE, log.p = FALSE)
  # pval.up[i, "pval.up.mod.go"]<-res.pnorm
  # # Down:
  # pval.down[i, "pval.down.mod.go"]<-1-res.pnorm
  # #### ####      
}