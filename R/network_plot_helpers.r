# Shared data preparation keeps plot intervals independent of stored CI levels.
nma_plot_level <- function(level) {
  if(length(level)!=1L || !is.numeric(level) || !is.finite(level) || level<=0 || level>=1)
    stop("ci_level must be between zero and one.")
  level
}

nma_plot_select <- function(object,strata=NULL) {
  nma_plot_check_input(object)
  e<-object$effects
  e$.plot_row<-seq_len(nrow(e))
  cols<-object$spec$stratum_cols
  if(is.null(cols)) cols<-character()
  if(!is.null(strata)) {
    if(!is.list(strata) || is.null(names(strata)) || anyDuplicated(names(strata)) ||
       any(!names(strata)%in%cols)) stop("strata must be a named list of fitted outcome/time columns.")
    for(nm in names(strata)) e<-e[as.character(e[[nm]])%in%as.character(strata[[nm]]),,drop=FALSE]
  }
  if(!nrow(e)) stop("No fitted effects match the requested strata.")
  e$.panel<-if(length(cols)) apply(e[,cols,drop=FALSE],1,function(v)
      paste(paste(cols,v,sep=" = "),collapse="; ")) else "Overall"
  e$.comparison<-paste(e$treatment_2,"-",e$treatment_1)
  object$effects<-e
  object
}

nma_plot_intervals <- function(object,type,level) {
  level<-nma_plot_level(level);e<-object$effects
  if(!all(c(type,paste0(type,"_se"))%in%names(e))) stop("Requested effect estimates are unavailable.")
  df<-if(paste0(type,"_df")%in%names(e)) e[[paste0(type,"_df")]] else rep(Inf,nrow(e))
  if(anyNA(df) || any(df<=0)) stop("Invalid inference degrees of freedom.")
  estimate<-e[[type]];se<-e[[paste0(type,"_se")]]
  critical<-stats::qt((1+level)/2,df=df)
  data.frame(estimate=estimate,se=se,df=df,lower=estimate-critical*se,upper=estimate+critical*se)
}

nma_plot_axis_label <- function(object,xlab,benefit_direction) {
  if(is.null(xlab)) {
    metric<-object$effect_size_metadata$metric
    xlab<-if(is.null(metric)) "Effect (treatment - comparator)" else paste0(metric," (treatment - comparator)")
  }
  if(!is.null(benefit_direction)) {
    benefit_direction<-match.arg(benefit_direction,c("higher","lower"))
    xlab<-paste0(xlab,"; ",if(benefit_direction=="lower") "lower" else "higher"," favors treatment before minus sign")
  }
  xlab
}

nma_plot_inference_note <- function(object,types,prediction=FALSE) {
  notes<-character()
  if("total"%in%types) notes<-c(notes,if(identical(object$inference,"CR1"))
    paste0("Total: study-cluster CR1; t intervals (df = ",object$df,")") else
    if(!is.null(object$fit$robust)) "Total: fitted robust covariance and contrast degrees of freedom" else "Total: model-based intervals")
  if(any(c("direct","indirect")%in%types)) notes<-c(notes,if(inherits(object,"nma_coherent"))
    "Direct/indirect: conditional GLS; fitted heterogeneity held fixed" else "Direct/indirect: comparison-based approximation")
  if(prediction) notes<-c(notes,"Dashed: prediction interval for a true effect in a new study")
  paste(notes,collapse="\n")
}

# Draw labels, estimates and intervals in a single bounded canvas. Text columns
# stay inside the device, including overlays with three estimate columns.
nma_draw_network_forest <- function(dat,types,level,main,xlab,colors,pch,lty,lwd=2,
                                    point_cex=.8,label_cex=.8,right_types=types,digits=3,
                                    ref_line=0,ref_col="gray55",offsets=NULL,note=NULL,
                                    prediction=FALSE,label_width=32,main_adj=.5,
                                    main_line=NULL,legend=FALSE,legend_title=NULL,
                                    legend_position="bottom",right_header=NULL,point_colors=colors) {
  if(is.null(offsets)) offsets<-stats::setNames(rep(0,length(types)),types)
  wrapped<-vapply(dat$comparison,function(s) paste(strwrap(s,width=label_width),collapse="\n"),character(1))
  lines<-lengths(strsplit(wrapped,"\n",fixed=TRUE))
  y<-rev(cumsum(rev(pmax(1,lines*.6)+.65)))
  bounds<-unlist(dat[,unlist(lapply(types,function(t) paste0(t,c("_lower","_upper")))),drop=FALSE])
  if(prediction) bounds<-c(bounds,dat$prediction_lower,dat$prediction_upper)
  bounds<-bounds[is.finite(bounds)]
  if(!is.null(attr(dat,"effect_limits"))) bounds<-attr(dat,"effect_limits")
  span<-if(length(bounds)) range(c(bounds,ref_line)) else c(-1,1)
  if(diff(span)==0) span<-span+c(-.5,.5)
  span<-span+c(-1,1)*diff(span)*.08
  old_mar<-graphics::par("mar");on.exit(graphics::par(mar=old_mar),add=TRUE)
  graphics::par(mar=c(5.8,.6,3.2,.6))
  graphics::plot.new()
  graphics::plot.window(xlim=c(0,1),ylim=c(0,max(y)+1.7),xaxs="i",yaxs="i")
  text_cex<-min(label_cex, if(length(right_types)>1) .72 else .85)
  label_space<-min(.38,max(.18,max(graphics::strwidth(wrapped,cex=label_cex))+.025))
  labels<-lapply(right_types,function(tp) {
    estimate<-dat[[tp]];lo<-dat[[paste0(tp,"_lower")]];hi<-dat[[paste0(tp,"_upper")]]
    fmt<-paste0("%.",digits,"f\n[%.",digits,"f, %.",digits,"f]")
    ifelse(is.finite(estimate)&is.finite(lo)&is.finite(hi),sprintf(fmt,estimate,lo,hi),"Not estimable")
  })
  colwidth<-if(length(labels)) max(.12,max(vapply(labels,function(z) max(graphics::strwidth(z,cex=text_cex)),numeric(1)))+.025) else 0
  available<-1-label_space-.23
  if(length(labels) && colwidth*length(labels)>available) {
    text_cex<-text_cex*available/(colwidth*length(labels))
    colwidth<-available/length(labels)
  }
  x0<-label_space;x1<-1-colwidth*length(labels)-.02
  transform<-function(x) x0+(x-span[1])/diff(span)*(x1-x0)
  graphics::segments(x0,y,x1,y,col="#EEEEEE")
  graphics::segments(transform(ref_line),0,transform(ref_line),max(y)+.65,lty=2,col=ref_col)
  graphics::text(.005,y,wrapped,adj=0,cex=label_cex)
  for(tp in types) {
    good<-is.finite(dat[[tp]])&is.finite(dat[[paste0(tp,"_lower")]])&is.finite(dat[[paste0(tp,"_upper")]])
    yy<-y[good]+offsets[[tp]]
    graphics::segments(transform(dat[[paste0(tp,"_lower")]][good]),yy,
                       transform(dat[[paste0(tp,"_upper")]][good]),yy,col=colors[[tp]],lty=lty[[tp]],lwd=lwd)
    graphics::points(transform(dat[[tp]][good]),yy,pch=pch[[tp]],col=point_colors[[tp]],cex=point_cex)
  }
  if(prediction) {
    good<-is.finite(dat$prediction_lower)&is.finite(dat$prediction_upper)
    graphics::segments(transform(dat$prediction_lower[good]),y[good]-.3,
                       transform(dat$prediction_upper[good]),y[good]-.3,lty=2,col="#777777",lwd=1.5)
  }
  for(j in seq_along(right_types)) {
    xx<-x1+.015+(j-.5)*colwidth
    graphics::text(xx,y,labels[[j]],cex=text_cex)
    header<-if(length(right_types)==1 && !is.null(right_header)) right_header else
      paste0(tools::toTitleCase(right_types[j]),"\n",100*level,"% CI")
    graphics::text(xx,max(y)+.95,header,cex=text_cex,font=2)
  }
  ticks<-pretty(span,4);ticks<-ticks[ticks>=span[1]&ticks<=span[2]]
  graphics::axis(1,at=transform(ticks),labels=format(ticks,trim=TRUE),cex.axis=.8)
  graphics::mtext(paste(strwrap(xlab,width=85),collapse="\n"),side=1,line=2.2,cex=.75)
  if(!is.null(note)) graphics::mtext(paste(strwrap(note,width=110),collapse="\n"),side=1,line=4,cex=.6)
  graphics::title(main=main,adj=main_adj,line=if(is.null(main_line)) 1 else main_line,cex.main=1)
  if(legend && !identical(legend_position,"none")) {
    graphics::legend(x=if(is.numeric(legend_position)) legend_position[1] else x0,
      y=if(is.numeric(legend_position)) legend_position[2] else if(legend_position=="bottom") 1 else max(y)+1.6,legend=tools::toTitleCase(types),
      col=unlist(colors[types]),pch=unlist(pch[types]),lty=unlist(lty[types]),
      horiz=TRUE,bty="n",cex=.65,title=legend_title)
  }
  invisible(dat)
}

nma_forest_panels <- function(object,dat,facet,draw) {
  panels<-if(facet) unique(object$effects$.panel) else "All strata"
  old<-graphics::par(no.readonly=TRUE);on.exit(graphics::par(old),add=TRUE)
  if(length(panels)>1) graphics::par(mfrow=c(length(panels),1))
  for(panel in panels) {
    part<-if(facet) dat[dat$panel==panel,,drop=FALSE] else dat
    if(!facet && length(unique(part$panel))>1) part$comparison<-paste(part$comparison,part$panel,sep=" | ")
    limits<-unlist(dat[,grepl("(lower|upper)$",names(dat)),drop=FALSE]);limits<-limits[is.finite(limits)]
    if(length(limits)) attr(part,"effect_limits")<-range(limits)
    draw(part,if(panel%in%c("Overall","All strata")) NULL else panel)
  }
  invisible(dat)
}

nma_plot_observations <- function(object) {
  dat<-nma_get_model_data(object)
  if(is.null(dat) || !all(c("study_id","treatment_1","treatment_2")%in%names(dat)))
    stop("Study/treatment observation data are required to count network evidence.")
  cols<-object$spec$stratum_cols
  measurements<-unique(c(cols,object$refit_args$outcome,object$refit_args$time))
  for(nm in measurements) dat[[nm]]<-object$refit_args$data[[nm]]
  if(length(cols)) {
    keys<-unique(object$effects[,cols,drop=FALSE])
    keep<-rep(FALSE,nrow(dat))
    for(j in seq_len(nrow(keys))) {
      member<-rep(TRUE,nrow(dat))
      for(nm in cols) member<-member & as.character(dat[[nm]])==as.character(keys[[nm]][j])
      keep<-keep|member
    }
    dat<-dat[keep,,drop=FALSE]
  }
  attr(dat,"measurement_columns")<-measurements
  dat
}

nma_graph_membership <- function(object) {
  dat<-nma_plot_observations(object);cols<-attr(dat,"measurement_columns")
  group_cols<-c("study_id",cols)
  group<-do.call(interaction,c(dat[,group_cols,drop=FALSE],list(drop=TRUE,lex.order=TRUE)))
  groups<-split(seq_len(nrow(dat)),group)
  members<-lapply(groups,function(ii) list(study=as.character(dat$study_id[ii[1]]),
                treatments=sort(unique(c(dat$treatment_1[ii],dat$treatment_2[ii])))))
  pair_rows<-do.call(rbind,lapply(members,function(m) {
    p<-t(utils::combn(m$treatments,2))
    data.frame(study=m$study,treatment_1=p[,1],treatment_2=p[,2])
  }))
  pair_rows<-unique(pair_rows)
  edges<-do.call(rbind,lapply(split(pair_rows,nma_edge_label(pair_rows$treatment_1,pair_rows$treatment_2)),function(d) {
    edge<-nma_edge_label(d$treatment_1[1],d$treatment_2[1])
    data.frame(treatment_1=d$treatment_1[1],treatment_2=d$treatment_2[1],
               direct_n_studies=length(unique(d$study)),
               direct_n_effects=sum(nma_edge_label(dat$treatment_1,dat$treatment_2)==edge))
  }))
  list(data=dat,edges=edges,multiarm=Filter(function(m) length(m$treatments)>2,members))
}
