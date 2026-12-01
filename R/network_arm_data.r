#' Construct network contrasts and covariance from independent arms
#'
#' One measurement per study and treatment is supported. For repeated continuous
#' outcomes or times use [network_meta_repeated()] or [network_smd_data()]. MD uses
#' independent arm mean variances; binary effects use normal/delta approximations.
#' SMD delegates to the joint delta-method constructor.
#' @param data Arm-level data.
#' @param study_id,treatment Column names identifying studies and treatments.
#' @param measure `MD`, `SMD`, `logOR`, `logRR`, or `RD`.
#' @param mean,sd,n Column names for continuous summaries and sample sizes.
#' @param events Event-count column for binary measures.
#' @param correction Nonnegative continuity correction for logOR/logRR. Applied
#'   to events and nonevents in every arm of a study with a zero cell. Zero
#'   correction rejects such studies rather than producing infinite effects.
#' @return A list containing contrast `data`, named study `sampling_covariance`
#'   blocks, and metadata. Effects are treatment_2 minus treatment_1 on the chosen
#'   scale. The first sorted arm within each study is the contrast baseline;
#'   the analysis reference is independently selected when fitting.
#' @examples
#' arms <- data.frame(study = 1, treatment = c("A", "B", "C"),
#'                    m = c(10, 12, 13), s = c(3, 4, 3), n = c(25, 30, 28))
#' network_arm_data(arms, "study", "treatment", "MD", mean = "m", sd = "s")
#' @export
network_arm_data <- function(data,study_id,treatment,measure=c("MD","SMD","logOR","logRR","RD"),
                             mean=NULL,sd=NULL,n="n",events=NULL,correction=.5) {
  measure<-match.arg(measure)
  needed<-c(study_id,treatment,n,if(measure %in% c("MD","SMD")) c(mean,sd) else events)
  if(!is.data.frame(data) || any(!needed %in% names(data)) ||
     (measure %in% c("MD","SMD") && (is.null(mean)||is.null(sd))) ||
     (!measure %in% c("MD","SMD") && is.null(events))) stop("Missing arm summary columns.")
  if(any(!stats::complete.cases(data[,needed,drop=FALSE]))) stop("Missing arm summaries.")
  if(anyDuplicated(data[,c(study_id,treatment)])) stop("One measurement per study and treatment is required.")
  if(any(!nzchar(as.character(data[[study_id]]))) || any(!nzchar(as.character(data[[treatment]])))) stop("Empty arm IDs.")
  if(!is.numeric(data[[n]]) || any(!is.finite(data[[n]])) || any(data[[n]]<=1)) stop("Arm sample sizes must exceed one.")
  if(measure=="SMD") return(network_smd_data(data,study_id,treatment,mean,sd,n))
  if(length(correction)!=1L || !is.finite(correction) || correction<0) stop("Invalid correction.")
  if(measure=="MD" && (!is.numeric(data[[mean]]) || !is.numeric(data[[sd]]) ||
     any(!is.finite(data[[mean]])) || any(!is.finite(data[[sd]])) || any(data[[sd]]<=0))) stop("Invalid mean or SD.")
  if(measure!="MD" && (!is.numeric(data[[events]]) || any(!is.finite(data[[events]])) ||
    any(data[[events]]<0 | data[[events]]>data[[n]]) || any(data[[events]]!=floor(data[[events]])) ||
    any(data[[n]]!=floor(data[[n]])))) stop("Invalid event counts or sample sizes.")
  out<-list();covariance<-list(); corrected<-character()
  for(s in sort(unique(as.character(data[[study_id]])))) {
    d<-data[as.character(data[[study_id]])==s,,drop=FALSE]
    d<-d[order(as.character(d[[treatment]])),,drop=FALSE]
    if(nrow(d)<2L) stop("Each study must contain at least two treatments.")
    N<-d[[n]]
    if(measure=="MD") {value<-d[[mean]];v<-d[[sd]]^2/N} else {
      E<-d[[events]];F<-N-E
      if(measure %in% c("logOR","logRR") && any(E==0 | F==0)) {
        if(correction==0) stop("Zero cells require positive correction for logarithmic effects.")
        E<-E+correction;F<-F+correction;N<-E+F;corrected<-c(corrected,s)
      }
      if(measure=="logOR") {value<-log(E/F);v<-1/E+1/F}
      if(measure=="logRR") {value<-log(E/N);v<-1/E-1/N}
      if(measure=="RD") {value<-E/N;v<-value*(1-value)/N}
    }
    C<-cbind(-1,diag(nrow(d)-1L))
    S<-C%*%diag(v,nrow=nrow(d))%*%t(C)
    ids<-paste0("obs",sum(vapply(out,nrow,integer(1)))+seq_len(nrow(C)))
    dimnames(S)<-list(ids,ids)
    out[[s]]<-data.frame(study_id=s,treatment_1=as.character(d[[treatment]][1]),
      treatment_2=as.character(d[[treatment]][-1]),effect=as.numeric(C%*%value),variance=diag(S),observation_id=ids)
    covariance[[s]]<-S
  }
  list(data=do.call(rbind,out),sampling_covariance=covariance,
       metadata=list(measure=measure,assumption="Independent randomized arms; one measurement per arm",
         correction=correction,corrected_studies=corrected,
         approximation=if(measure=="MD") "Normal arm means" else "Normal/delta contrast approximation"))
}
