plot_device <- function(code) {
  f<-tempfile(fileext=".pdf");grDevices::pdf(f,width=11,height=8)
  on.exit({grDevices::dev.off();unlink(f)},add=TRUE)
  force(code)
}

test_that("forest intervals honor requested levels and robust degrees of freedom", {
  f<-consistent_fit(consistent_fixture(),inference="CR1")
  p<-plot_device(network_forest_plot(f,ci_level=.90,order_by="comparison",prediction=TRUE))
  expect_equal(p$lower,p$estimate-stats::qt(.95,5)*p$se)
  o<-plot_device(network_forest_overlay_plot(f,ci_level=.99,order_by="comparison",right_label="none"))
  expect_equal(o$total_lower,o$total-stats::qt(.995,5)*o$total_se)
  expect_equal(o$direct_lower,o$direct-stats::qnorm(.995)*o$direct_se)
  pred<-network_prediction_intervals(f,level=.90)
  expect_equal(p$prediction_lower,pred$prediction_lower[match(p$comparison,paste(pred$treatment_2,"-",pred$treatment_1))])
  expect_error(plot_device(network_forest_plot(f,ci_level=1)),"ci_level")
})

test_that("strata remain identifiable and selectable in forests", {
  d<-consistent_fixture();dd<-d;dd$id<-paste0(dd$id,"x");d$o<-"anxiety";dd$o<-"depression"
  f<-consistent_fit(rbind(d,dd),outcome="o",treatment_effects="by_outcome")
  p<-plot_device(network_forest_plot(f,facet=TRUE))
  expect_setequal(p$panel,c("o = anxiety","o = depression"))
  selected<-plot_device(network_forest_plot(f,strata=list(o="anxiety")))
  expect_equal(nrow(selected),3)
  expect_error(plot_device(network_forest_plot(f,strata=list(o="missing"))),"No fitted")
})

test_that("graphs count unique study memberships and include unreported multi-arm edges", {
  d<-consistent_fixture();f<-consistent_fit(d)
  g<-nma_network_graph_data(f)
  expect_equal(g$nodes$weight,rep(6,3))
  expect_equal(g$edges$direct_n_studies,rep(6L,3))
  bc<-g$edges$treatment_1=="B" & g$edges$treatment_2=="C"
  expect_equal(g$edges$direct_n_effects[bc],0L)
  f$effects$direct<-NA_real_
  expect_equal(nma_network_graph_data(f)$edges,g$edges)
  expect_silent(plot_device(network_graph_plot(f,edge_label=TRUE,show_multiarm=TRUE)))
})

test_that("graph labels clear nodes and edge lines without changing evidence", {
  f <- consistent_fit(consistent_fixture())
  before <- serialize(f,NULL)
  raw <- nma_network_graph_data(f,node_size="equal",edge_width="studies")
  g <- plot_device(network_graph_plot(f,node_size="equal",edge_width="studies",
    edge_label=TRUE,node_cex_range=c(3,3),label_offset=.06,edge_label_offset=.04))
  expect_identical(g$nodes,raw$nodes)
  expect_identical(g$edges,raw$edges)
  expect_true(all(sqrt(g$node_labels$x^2+g$node_labels$y^2)>1.06))
  a <- match(g$edges$treatment_1,g$nodes$treatment)
  b <- match(g$edges$treatment_2,g$nodes$treatment)
  dx <- g$nodes$x[b]-g$nodes$x[a]; dy <- g$nodes$y[b]-g$nodes$y[a]
  mx <- (g$nodes$x[a]+g$nodes$x[b])/2; my <- (g$nodes$y[a]+g$nodes$y[b])/2
  expect_equal((-(g$edge_labels$x-mx)*dy+(g$edge_labels$y-my)*dx)/sqrt(dx^2+dy^2),
               rep(.04,length(mx)),tolerance=1e-12)
  fraction <- ((g$edge_labels$x-g$nodes$x[a])*dx+(g$edge_labels$y-g$nodes$y[a])*dy)/(dx^2+dy^2)
  expect_true(all(fraction>=.35-1e-12 & fraction<=.65+1e-12))
  above <- plot_device(network_graph_plot(f,label_position="above"))
  expect_equal(above$node_labels$x,above$nodes$x)
  expect_true(all(above$node_labels$y>above$nodes$y))
  old <- plot_device(network_graph_plot(f,label_position="center",edge_label=TRUE,
    edge_label_offset=0,edge_label_bg=NA))
  expect_equal(old$node_labels$x,old$nodes$x)
  expect_equal(old$node_labels$y,old$nodes$y)
  expect_equal((-(old$edge_labels$x-mx)*dy+(old$edge_labels$y-my)*dx),rep(0,length(mx)),tolerance=1e-12)
  expect_identical(serialize(f,NULL),before)
  expect_error(plot_device(network_graph_plot(f,label_offset=-1)),"label_offset")
  expect_error(plot_device(network_graph_plot(f,edge_label_offset=NA_real_)),"edge_label_offset")
})

test_that("rank direction changes calculations and local seeds preserve RNG", {
  f<-consistent_fit(consistent_fixture())
  set.seed(8);before<-.Random.seed
  high<-network_rankings(f,"higher",nsim=2000)
  low<-network_rankings(f,"lower",nsim=2000)
  expect_identical(before,.Random.seed)
  expect_equal(high$rank_probability,low$rank_probability[,3:1],ignore_attr=TRUE)
  expect_equal(rowSums(high$rank_probability),rep(1,3),ignore_attr=TRUE)
  expect_identical(low$benefit_direction,"lower")
})

test_that("incoherence plots retain covariance and distinguish test methods", {
  d<-data.frame(id=as.character(1:30),s=1:30,a=rep(c("A","A","B"),10),b=rep(c("B","C","C"),10),
                g=rep(c(.2,.4,.8),10),v=.04)
  f<-consistent_fit(d)
  p<-plot_device(network_incoherence_plot(f,ci_level=.90))
  expect_equal(p$se^2,f$effects$direct_se^2+f$effects$indirect_se^2-2*f$effects$direct_indirect_covariance)
  expect_equal(p$difference_lower,p$difference-stats::qnorm(.95)*p$se)
  tests<-plot_device(network_incoherence_plot(f,display="tests",method="ML"))
  expect_equal(tests$p_value[1],network_design_incoherence(f,"ML")$global$p_value)
  expect_error(plot_device(network_incoherence_plot(f,method="ML")),"display='tests'")
})

test_that("trajectories use model prediction and exports close devices on error", {
  d<-consistent_fixture();dd<-d;dd$id<-paste0(dd$id,"x");d$time<-0;dd$time<-6;dd$g<-dd$g+.1
  f<-consistent_fit(rbind(d,dd),time="time",treatment_effects="by_time")
  p<-plot_device(network_trajectory_plot(f,"time",prediction=TRUE))
  expected<-stats::predict(f,p,se.fit=TRUE,interval="prediction")
  expect_equal(p$lower,expected$lower)
  before<-grDevices::dev.cur();file<-tempfile(fileext=".pdf")
  expect_error(network_plot_export(function() stop("test error"),file),"test error")
  expect_equal(grDevices::dev.cur(),before);unlink(file)
})

test_that("graphs do not infer a multi-arm pair across different measurements", {
  d<-consistent_fixture();d$time<-rep(c(0,6),6)
  f<-consistent_fit(d,time="time",treatment_effects="common")
  g<-nma_network_graph_data(f)
  expect_equal(nrow(g$edges),2)
  expect_equal(g$nodes$weight,rep(6,3))
})

test_that("rank plots require a scientific benefit direction", {
  f<-consistent_fit(consistent_fixture())
  expect_error(network_rankings(f),"benefit_direction")
  expect_error(plot_device(network_rank_plot(f)),"benefit_direction")
})

test_that("reference forests reorient intervals and retain original prediction targets", {
  f <- consistent_fit(consistent_fixture(),reference="B",inference="CR1")
  original <- serialize(f,NULL)
  p <- plot_device(network_forest_plot(f,comparisons="reference",prediction=TRUE,ci_level=.90))
  expect_equal(nrow(p),2L)
  expect_setequal(p$comparison,c("A - B","C - B"))
  nd <- data.frame(treatment_1="B",treatment_2=sub(" - B$","",p$comparison))
  expected <- predict(f,nd,se.fit=TRUE,interval="confidence",level=.90)
  expect_equal(p$estimate,expected$estimate,tolerance=1e-10)
  expect_equal(p$lower,expected$lower,tolerance=1e-10)
  expect_equal(p$upper,expected$upper,tolerance=1e-10)
  pred <- predict(f,nd,se.fit=TRUE,interval="prediction",level=.90)
  expect_equal(p$prediction_lower,pred$lower,tolerance=1e-10)
  expect_equal(p$prediction_upper,pred$upper,tolerance=1e-10)
  expect_identical(serialize(f,NULL),original)
  expect_error(plot_device(network_forest_plot(f,comparisons="invalid")),"arg")
})

test_that("bar rankograms and heatmaps preserve the same joint rank probabilities", {
  f <- consistent_fit(consistent_fixture())
  set.seed(42); before <- .Random.seed
  heat <- plot_device(network_rank_plot(f,"lower",nsim=1000,seed=23))
  bars <- plot_device(network_rank_plot(f,"lower",nsim=1000,seed=23,type="bar"))
  expect_identical(bars,heat)
  expect_identical(.Random.seed,before)
  expect_equal(bars$rankings$p_best,
    unname(bars$rank_probability[bars$rankings$treatment,"rank_1"]))
  expect_identical(bars$rankings$sucra,bars$rankings$sucr_a)
  expect_error(plot_device(network_rank_plot(f,"lower",type="invalid")),"arg")
})

test_that("plot size controls leave computations and graphics settings unchanged", {
  f <- consistent_fit(consistent_fixture())
  plot_device({
    graphics::par(family="serif",font=2)
    old <- graphics::par(c("family","font","cex"))
    small <- network_rank_plot(f,"lower",nsim=200,seed=5,label_cex=.6,value_cex=.5)
    large <- network_rank_plot(f,"lower",nsim=200,seed=5,label_cex=1.1,value_cex=1.2)
    expect_identical(small,large)
    expect_identical(graphics::par(c("family","font","cex")),old)
    small <- network_nodesplit_plot(f,point_cex=.5,label_cex=.6)
    large <- network_nodesplit_plot(f,point_cex=1.5,label_cex=1)
    expect_identical(small,large)
    for(display in c("difference","nodesplit","tests")) {
      small <- network_incoherence_plot(f,display=display,point_cex=.5,label_cex=.6)
      large <- network_incoherence_plot(f,display=display,point_cex=1.5,label_cex=1)
      expect_identical(small,large)
    }
  })
})
