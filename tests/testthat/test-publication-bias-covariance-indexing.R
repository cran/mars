pb_index_fixture <- function(local=TRUE) {
  dat<-data.frame(study=c("a","a","a","b"),id=factor(c(2,1,2,2),levels=1:2),
                  y=c(.2,.1,.3,.4))
  local_block<-matrix(c(.04,.005,.002,.005,.09,.003,.002,.003,.16),3)
  if(local) {
    Ss<-list(a=local_block,b=matrix(.12,1))
    Ss<-lapply(Ss,function(S){attr(S,"observation_local")<-TRUE;S})
  } else {
    Ss<-list(a=matrix(c(.09,.01,.01,.16),2),b=diag(c(.04,.12)))
  }
  list(data=dat,study_id="study",effect_id="id",effect_size_name="y",
       design_matrix=cbind(1,c(1,2,3,4)),Ss=Ss,structure="UN",
       est_values=list(Tau=matrix(c(.1,.02,.02,.8),2)))
}
pb_matrix_values <- function(x) matrix(as.numeric(x),nrow(x),ncol(x))

test_that("observation-local sampling and category heterogeneity remain separate", {
  f<-pb_index_fixture()
  z<-pb_extract_model_inputs(f)
  expect_equal(pb_matrix_values(z$blocks[[1]]$sampling_cov),pb_matrix_values(f$Ss$a))
  expect_equal(attr(z$blocks[[1]]$sampling_cov,"tau_index"),c(2,1,2))
  Z<-rbind(c(0,1),c(1,0),c(0,1))
  expected<-pb_matrix_values(f$Ss$a)+Z%*%f$est_values$Tau%*%t(Z)
  expect_equal(pb_matrix_values(z$blocks[[1]]$full_cov),expected)
  expect_equal(as.numeric(z$blocks[[2]]$full_cov),.92)
  expect_equal(z$vi,c(.04,.09,.16,.12))
  expect_equal(unlist(lapply(z$blocks,function(b)b$se_sampling^2)),z$vi)
  # The sparse audit reproduction: only category 2, sampling variance .09.
  f$data<-f$data[4,,drop=FALSE];f$design_matrix<-f$design_matrix[4,,drop=FALSE]
  f$Ss<-list(b=structure(matrix(.09,1),observation_local=TRUE))
  expect_equal(as.numeric(pb_extract_model_inputs(f)$blocks[[1]]$full_cov),.89)
})

test_that("category-indexed sampling matrices use the same outcome mapping", {
  f<-pb_index_fixture(FALSE);z<-pb_extract_model_inputs(f)
  Z<-rbind(c(0,1),c(1,0),c(0,1))
  expect_equal(pb_matrix_values(z$blocks[[1]]$sampling_cov),Z%*%f$Ss$a%*%t(Z))
  expect_equal(pb_matrix_values(z$blocks[[1]]$full_cov),
               Z%*%(f$Ss$a+f$est_values$Tau)%*%t(Z))
  expect_equal(z$vi,c(.16,.09,.16,.12))
  expect_equal(as.numeric(z$blocks[[2]]$full_cov),.92)
})

test_that("interleaving and permuting observations preserves aligned covariance", {
  f<-pb_index_fixture();original<-pb_extract_model_inputs(f)
  ix<-c(4,3,1,2);within_a<-c(3,1,2)
  f$data<-f$data[ix,];f$design_matrix<-f$design_matrix[ix,,drop=FALSE]
  f$Ss$a<-f$Ss$a[within_a,within_a]
  attr(f$Ss$a,"observation_local")<-TRUE
  f$Ss<-f$Ss[c("b","a")]
  z<-pb_extract_model_inputs(f)
  expect_equal(z$yi,original$yi[ix])
  expect_equal(z$vi,original$vi[ix])
  expect_equal(z$blocks[[1]]$y,original$blocks[[1]]$y[within_a])
  expect_equal(z$blocks[[1]]$X,original$blocks[[1]]$X[within_a,,drop=FALSE])
  expect_equal(pb_matrix_values(z$blocks[[1]]$full_cov),
               pb_matrix_values(original$blocks[[1]]$full_cov)[within_a,within_a])
})

test_that("invalid category and block mappings fail instead of guessing", {
  f<-pb_index_fixture()
  f$data$id<-c(2,1,2,3)
  expect_error(pb_extract_model_inputs(f),"heterogeneity covariance")
  f$data$id<-c(2,1,2,NA)
  expect_error(pb_extract_model_inputs(f),"positive integers")
  f<-pb_index_fixture();names(f$Ss)<-c("a","wrong")
  expect_error(pb_extract_model_inputs(f),"match study IDs exactly")
  f<-pb_index_fixture();f$est_values$Tau<-NULL
  expect_equal(pb_matrix_values(pb_extract_model_inputs(f)$blocks[[1]]$full_cov),
               pb_matrix_values(f$Ss$a))
  f<-pb_index_fixture();f$Ss$a<-structure(diag(2),observation_local=TRUE)
  expect_error(pb_extract_model_inputs(f),"dimensions do not match")
  expect_error(pb_align_block_indices(list(1:2,3:4),list(diag(3),matrix(1)),4),
               "cannot infer observation alignment")
})

test_that("fitted repeated-category network covariance matches the parent model", {
  d<-data.frame(s=rep(1:6,each=3),a="A",b=rep(c("B","B","C"),6),
                g=seq(.1,.9,length.out=18),v=rep(c(.04,.09,.16),6))
  check<-function(dat) {
    dat$comparison<-factor(dat$b)
    f<-estimation(effect_name="g",data=dat,studyID="s",effectID="comparison",variance="v",
      varcov_type="multilevel",structure="DIAG2",estimation_method="MLE")
    z<-pb_extract_model_inputs(f)
    expected<-solve(f$invPsi)
    actual<-as.matrix(Matrix::bdiag(lapply(z$blocks,function(b)b$full_cov)))
    expect_equal(unname(actual),unname(as.matrix(expected)),tolerance=1e-9)
    expect_equal(z$vi,f$data$v)
    expect_equal(unlist(lapply(z$blocks,function(b)b$se_sampling^2)),f$data$v)
    expect_equal(pb_matrix_values(z$blocks[[1]]$sampling_cov),diag(f$data$v[1:3]))
    # Repeated B observations form a supported bivariate component.
    expect_no_error(pb_assert_independent_covariance(z$blocks[[1]]$full_cov))
  }
  check(d)
  check(d[c(seq(18,3,-3),seq(17,2,-3),seq(16,1,-3)),])
})
