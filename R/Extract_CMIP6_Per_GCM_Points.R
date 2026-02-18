#' Extract_Points_Per_GCM
#'
#' @description
#' Extracting the CMIP6 climate data (1950-2100) at a set of points for a given GCM name.
#' Twelve representatvie CMIP6 climate projections for Alberta were selected and statistically downscaled at 10km by MBCDS.
#' A list of the selected twelve CMIP6 climate projections is included in this package: data(CMIP6.GCMs.Info).
#'
#' @references
#' MBCDS:
#' Eum, H.-I., Gupta, A., Dibike, Y., 2020. Effects of univariate and multivariate statistical downscaling methods on climatic and hydrologic indicators for Alberta, Canada. Journal of Hydrology 588, 125065. https://doi.org/10.1016/j.jhydrol.2020.125065
#'
#' Eum, H.-I., Fajard, B., Tang, T., Gupta, A., 2023. Potential changes in climate indices in Alberta under projected global warming of 1.5–5 °C. Journal of Hydrology: Regional Studies 47, 101390. https://doi.org/10.1016/j.ejrh.2023.101390
#'
#' @param List.Points A array or matrix of points:  Lon and Lat in degrees
#' @param Project.Name Project (or a Basin) name
#' @param Path.CMIP6 Folder that stores CMIP6 climate projections
#' @param GCM_Name CMIP6 GCM name, ex: BCC-CSM2-MR
#' @param Start.Year Start year to extract CMIP6 climate data (default=1950)
#' @param End.Year Ending year to extract CMIP6 climate data (default=2100)
#' @param Output.Path Output folder to store outputs
#'
#' @return Location data (Lat, Lon and Elevation), Precipitation, (Min/Max) Temperature
#' @export
#'
#' @examples Extract_CMIP6_Box(c(-117.0,-110.0,49.0,53.0),"SSRB","Input/CMIP6",
#' Buffer=1.0,Start.Year=1950,End.Year=2100,Output.Path="Output")
Extract_CMIP6_Per_GCM_Box<-function(List.Points,Project.Name,Path.CMIP6,GCM_Name,Start.Year=1950,End.Year=2100,Output.Path,...){

  library(raster)
  library(sp)
  library(data.table)
  data(Grid.Hybrid)
  data(CMIP6.GCMs.Info)
  data(Grid.Hybrid.Ele)
  #---------------------------------------------------------------
  N.Points<-nrow(List.Points)
  Loc.Point.in.Hybrid<-array(NA,dim=c(N.Points))

  for(iP in 1:N.Points) {
    Lon.Lat.Target<-List.Points[iP,]
    Distance<-as.data.frame(as.numeric(distm(Grid.Hybrid,Lon.Lat.Target)))  # require "geosphere"
    Loc.Nearest.Grid<-which(Distance==min(Distance))
    Loc.Point.in.Hybrid[iP]<-Loc.Nearest.Grid
  }

  #-------------------------------------------------------------------
  NGCMs<-nrow(CMIP6.GCMs.Info)
  SSP.Info<-CMIP6.GCMs.Info[2:ncol(CMIP6.GCMs.Info)]
  CMIP6_GCM_names <- CMIP6.GCMs.Info[,1]

  First_Yr_Hist=1950 #For climate models
  End_Yr_Hist=2014 #For climate models
  First_Yr_Future=as.numeric(End_Yr_Hist)+1
  End_Yr_Future=2100

  bd.All<-as.Date(paste(First_Yr_Hist,"-01-01",sep=""))  #1950
  ed.All<-as.Date(paste(End_Yr_Future,"-12-31",sep=""))      #2100
  Date.All<-as.Date((seq(bd.All,ed.All,by="1 day")))

  Date.Start.Extract<-as.Date(paste(Start.Year,"-01-01",sep=""))  #1950
  Date.End.Extract<-as.Date(paste(End.Year,"-12-31",sep=""))       #2100

  Line.Start.Year<-which(Date.All==Date.Start.Extract)
  Line.End.Year<-which(Date.All==Date.End.Extract)

  Date.Extract<-Date.All[Line.Start.Year:Line.End.Year]

  Method<-'MBCDS'
  #===========================================================================================
  # GCM's name selected
  CMIP6_GCM_names<-GCM_names
  Order.GCM<-which(CMIP6_GCM_names==GCM_Name)
  if(length(Order.GCM)==0){
    stop("Please check out the GCM name with the list of selected GCMs for Alberta")
  }
  GCM_Selected<-CMIP6_GCM_names[Order.GCM]
  Num.rcp<-length(which(!is.na(SSP.Info[Order.GCM,])))

  VAR_Ref<-Read_CMIP6_CSV_Hist(Path.CMIP6,GCM_Selected,First_Yr_Hist,End_Yr_Hist,Method)

  for (iSSP in 1:Num.rcp){
    SSP<-SSP.Info[Order.GCM,iSSP]

    VAR_Fut<-Read_CMIP6_CSV_Fut(Path.CMIP6,GCM_Selected,First_Yr_Future,End_Yr_Future,Method,SSP)

    Var.pr<-rbind(VAR_Ref$Var_pr,VAR_Fut$Var_pr)
    Var.tmax<-rbind(VAR_Ref$Var_tmax,VAR_Fut$Var_tmax)
    Var.tmin<-rbind(VAR_Ref$Var_tmin,VAR_Fut$Var_tmin)
    rm(VAR_Fut)
    gc() # memory refresh
    #------------Selecting data within a target region ---------------------------
    Var.Pr.Target<-Var.pr[(Line.Start.Year:Line.End.Year),Loc.Point.in.Hybrid]
    Var.Pr.Target<-round(Var.Pr.Target,2)
    Var.tmax.Target<-Var.tmax[(Line.Start.Year:Line.End.Year),Loc.Point.in.Hybrid]
    Var.tmax.Target<-round(Var.tmax.Target,1)
    Var.tmin.Target<-Var.tmin[(Line.Start.Year:Line.End.Year),Loc.Point.in.Hybrid]
    Var.tmin.Target<-round(Var.tmin.Target,1)
    colnames(Var.Pr.Target)<-paste0('Grid_',c(1:length(Loc.Point.in.Hybrid)))
    rownames(Var.Pr.Target)<-as.character(Date.Extract)
    colnames(Var.tmax.Target)<-paste0('Grid_',c(1:length(Loc.Point.in.Hybrid)))
    rownames(Var.tmax.Target)<-as.character(Date.Extract)
    colnames(Var.tmin.Target)<-paste0('Grid_',c(1:length(Loc.Point.in.Hybrid)))
    rownames(Var.tmin.Target)<-as.character(Date.Extract)
    #------------Writing CMIP6 climate scenarios ---------------------------
    write.csv(Var.Pr.Target,file=paste0(Output.Path,'/',Project.Name,'_',GCM_Selected,'_',SSP,'_prcp_',Start.Year,'-',End.Year,'.csv'),row.names = T)
    write.csv(Var.tmax.Target,file=paste0(Output.Path,'/',Project.Name,'_',GCM_Selected,'_',SSP,'_tmax_',Start.Year,'-',End.Year,'.csv'),row.names = T)
    write.csv(Var.tmin.Target,file=paste0(Output.Path,'/',Project.Name,'_',GCM_Selected,'_',SSP,'_tmin_',Start.Year,'-',End.Year,'.csv'),row.names = T)
  }
  rm(VAR_Ref)
  gc() # memory refresh

}



