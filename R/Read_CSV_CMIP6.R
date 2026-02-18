#=======================================================================================
#' Read future climate projections
#'
#' @param Folder.Path Folder that stores future climate data (csv format)
#' @param GCM_Selected GCM name
#' @param Fut_Start_Year Start year of CMIP6 climate projections (default=2015)
#' @param Fut_Ending_Year End year of CMIP6 climate projections (default=2100)
#' @param SDM Statistical downscaling method (default='MBCDS')
#' @param SSP SSP scenario (e.g., ssp126, ssp585,etc)

#'
#' @return Arrays of climate data from 2015 to 2100 for daily precipitatioin and min/max temperature
#' @export
#'
#' @examples
Read_CMIP6_CSV_Fut<-function(Folder.Path,GCM_Selected,Fut_Start_Year=2015,Fut_Ending_Year=2100,SDM,SSP,...){

  for (iYear in Fut_Start_Year:Fut_Ending_Year) {
    print(c(GCM_Selected,SDM,"Year",iYear,SSP))
    fileName.pr<-paste(Folder.Path,"/",GCM_Selected,"/Downscaled_",GCM_Selected,"_MBCDS_",SSP,"_pr_",iYear,".csv",sep="")
    fileName.tmin<-paste(Folder.Path,"/",GCM_Selected,"/Downscaled_",GCM_Selected,"_MBCDS_",SSP,"_tmin_",iYear,".csv",sep="")
    fileName.tmax<-paste(Folder.Path,"/",GCM_Selected,"/Downscaled_",GCM_Selected,"_MBCDS_",SSP,"_tmax_",iYear,".csv",sep="")
    Var_pr_Yearly<-fread(fileName.pr) # fread requires the "data.table" package, much faster than read.table
    Var_tmin_Yearly<-fread(fileName.tmin)
    Var_tmax_Yearly<-fread(fileName.tmax)

    if(iYear==Fut_Start_Year) {
      Var_pr<-Var_pr_Yearly[,-c(1:2)] # remove first two column (lon & lat)
      Var_tmin<-Var_tmin_Yearly[,-c(1:2)]
      Var_tmax<-Var_tmax_Yearly[,-c(1:2)]
    } else {
      Var_pr<-cbind(Var_pr,Var_pr_Yearly[,-c(1:2)])
      Var_tmin<-cbind(Var_tmin,Var_tmin_Yearly[,-c(1:2)])
      Var_tmax<-cbind(Var_tmax,Var_tmax_Yearly[,-c(1:2)])
    }

    #print(ncol(Var_pr_Yearly[,-c(1:2)]))
  }

  Var_pr<-t(Var_pr)   # transpose matrix
  Var_tmin<-t(Var_tmin)
  Var_tmax<-t(Var_tmax)
  return(list(Var_pr=Var_pr,Var_tmin=Var_tmin,Var_tmax=Var_tmax))
}

#' Read historical climate scenarios
#'
#' @param Folder.Path Folder that stores future climate data (csv format)
#' @param GCM_Selected GCM name
#' @param Ref_Start_Year Start year of CMIP6 historical climate scenarios (default=1950)
#' @param Ref_Ending_Year End year of CMIP6 historical climate scenarios (default=2014)
#' @param SDM Statistical downscaling method (default='MBCDS')
#'
#' @return Arrays of climate data from 1950 to 2014 for daily precipitatioin and min/max temperature
#' @export
#'
#' @examples
Read_CMIP6_CSV_Hist<-function(Folder.Path,GCM_Selected,Ref_Start_Year,Ref_Ending_Year,SDM,...){
  for (iYear in Ref_Start_Year:Ref_Ending_Year) {
    print(c(GCM_Selected,SDM,"Year",iYear,"Historical"))
    fileName.pr<-paste(Folder.Path,"/",GCM_Selected,"/Downscaled_",GCM_Selected,"_MBCDS_","historical","_pr_",iYear,".csv",sep="")
    fileName.tmin<-paste(Folder.Path,"/",GCM_Selected,"/Downscaled_",GCM_Selected,"_MBCDS_","historical","_tmin_",iYear,".csv",sep="")
    fileName.tmax<-paste(Folder.Path,"/",GCM_Selected,"/Downscaled_",GCM_Selected,"_MBCDS_","historical","_tmax_",iYear,".csv",sep="")
    Var_pr_Yearly<-fread(fileName.pr) # fread requires the "data.table" package, much faster than read.table
    Var_tmin_Yearly<-fread(fileName.tmin)
    Var_tmax_Yearly<-fread(fileName.tmax)
    if(iYear==Ref_Start_Year) {
      Var_pr<-Var_pr_Yearly[,-c(1:2)] # remove first two column (lon & lat)
      Var_tmin<-Var_tmin_Yearly[,-c(1:2)]
      Var_tmax<-Var_tmax_Yearly[,-c(1:2)]
    } else {
      Var_pr<-cbind(Var_pr,Var_pr_Yearly[,-c(1:2)])
      Var_tmin<-cbind(Var_tmin,Var_tmin_Yearly[,-c(1:2)])
      Var_tmax<-cbind(Var_tmax,Var_tmax_Yearly[,-c(1:2)])
    }
    #print(ncol(Var_pr_Yearly[,-c(1:2)]))
  }

  Var_pr<-t(Var_pr)   # transpose matrix
  Var_tmin<-t(Var_tmin)
  Var_tmax<-t(Var_tmax)
  return(list(Var_pr=Var_pr,Var_tmin=Var_tmin,Var_tmax=Var_tmax))
}
