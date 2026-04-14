get_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)

  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  }

  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    return(dirname(normalizePath(rstudioapi::getSourceEditorContext()$path)))
  }

  normalizePath(getwd())
}

set_output <- function(subfolder = NULL) {
  base_data <- "output_data"
  base_plot <- "output_plot"

  output_data <- if (is.null(subfolder)) {
    paste0(base_data, "/")
  } else {
    paste0(file.path(base_data, subfolder), "/")
  }

  output_plot <- if (is.null(subfolder)) {
    paste0(base_plot, "/")
  } else {
    paste0(file.path(base_plot, subfolder), "/")
  }

  dir.create(output_data, recursive = TRUE, showWarnings = FALSE)
  dir.create(output_plot, recursive = TRUE, showWarnings = FALSE)

  assign("output_data", output_data, envir = parent.frame())
  assign("output_plot", output_plot, envir = parent.frame())
}

################################################################################
message("10 # HELPER FUNCTIONS")
################################################################################
sAg=function(df,values,catagories,fn="mean"){
  s=paste0("aggregate(cbind(",paste(values,collapse=","),")~",paste(catagories,collapse="+"),",data=df,",fn,")")
  print(s)
  eval(parse(t=s))
}

qShannon=function(x){x=x[x!=0];s=sum(x);-sum(x/s*log(x/s))}

qRichness=function(x){x=x[x!=0];s=sum(x);-sum(x/s*log(x/s))*log(length(x))}

qIdealScore=function(x,y=c(rep(1/length(x),length(x)))){
  sum(abs((x/sum(x))-(y/sum(y))))*100}

################################################################################
pasteC=function(x){paste(x,collapse=",")}

qOrder=function(df,columns){
  if(length(columns) > 1){
    df[do.call(order, df[columns]), ]
  } else {
    df[order(df[[columns]]), ]
  }
}
################################################################################

# Convert aligned column groups into a long-form table.
qLong=function(df,cList){
  cList
  unlist(cList[2])
  for(w in 1:length(cList)){assign(names(cList[w]),unlist(cList[w]))}
  increaseBy=length(unlist(cList[1]))
  
  for(z in names(cList)){
    s=paste0("df$",z,"=NA")
    print(s)
    eval(parse(text=s))
  }
  
  mLength=increaseBy+length(cList)
  abc=paste0("a",1:mLength)
  abc=paste0("a",1:increaseBy)
  s=paste0(paste0(abc,collapse="="),"=df")
  eval(parse(t=s))
  
  #### first vector set to specific columns
  for (v in 1:increaseBy) {
    w=unlist(cList[1])
    s=paste0(abc[v],"[,names(cList[1])]=df[,w[v]]")
    print(s)
    print(names(cList[1]))
    print(w[v])
    eval(parse(t=s))
  }
  #### other vectors set to first vector
  wVector=vector(length=nrow(df))
  for(u in 2:length(cList)){
    w=unlist(cList[u])
    for (v in 1:increaseBy) {
      wVector[]=w[v]
      s= paste0(abc[v],"$",names(cList[u]),"=wVector")
      print(s)
      eval(parse(t=s))
    }}
  
  #combine rows
  
  nR=(nrow(df)-1)*increaseBy
  for(q in 1:increaseBy){
    iR=nR+q
    s=paste0(abc[q],"$rn=seq(q,iR,increaseBy)")
    print(s)
    eval(parse(t=s))
    s=paste0("row.names(",abc[q],")=seq(q,iR,increaseBy)")
    print(s)
    eval(parse(t=s))}
  
  s=paste0("df=rbind(",pasteC(abc[1:increaseBy]),")")
  print(s)
  eval(parse(t=s))
  df
}
################################################################################
