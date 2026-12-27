# Render maps separately from numerical analysis. Supply the GeoJSON file as the first argument.
source("R/00_common.R")
mapfile <- commandArgs(TRUE)[1]
if(is.na(mapfile)) mapfile <- "data/china_provinces_source.geojson"
if(!file.exists(mapfile)) stop("Provide the source boundary file as described in README.md")
folder <- file.path("results","maps",format(Sys.time(),"%Y%m%d_%H%M%S"))
stopifnot(dir.create(folder,recursive=TRUE))
assert <- function(ok,...) if(!isTRUE(ok))stop("Map check failed at ",deparse(sys.call(-1))[1])
capture_warnings <- function(x,context) x
save_map <- function(obj,name,w=FIG_WIDTH_MM,h=FIG_HEIGHT_MM){
  message(name)
  ragg::agg_png(file.path(folder,paste0(name,".png")),w,h,units="mm",res=600,background="white")
  grid::grid.draw(obj)
  dev.off()
  cairo_pdf(file.path(folder,paste0(name,".pdf")),w/25.4,h/25.4,bg="white",family="Arial")
  grid::grid.draw(obj)
  dev.off()
  invisible(NULL)
}
# Read aggregate counts, never individual reports.
a <- result("descriptive/provincial")
a$province_code <- as.character(a$province_code)
SUBTYPES <- names(a)[8:16]
g <- sf::st_read(mapfile,quiet=TRUE,stringsAsFactors=FALSE)
FONT_FAMILY <- 'Arial'
BASE_SIZE <- 10

LABEL_SIZE_MULTIPLIER <- 2
LEGEND_TITLE_SIZE <- 10*LABEL_SIZE_MULTIPLIER
PANEL_TAG_SIZE <- 12*LABEL_SIZE_MULTIPLIER
INSET_TITLE_SIZE <- 8*LABEL_SIZE_MULTIPLIER

SHOW_INSET_TITLE <- FALSE
INSET_TITLE_TEXT <- 'South China Sea'
INSET_WIDTH_MM <- 50

EXPORT_NEUTRAL_MAP <- FALSE
SCALE_TEXT_MULTIPLIER <- 2

SHOW_FIGURE_TITLES <- FALSE
SHOW_FIGURE_CAPTIONS <- FALSE
PANEL_TAG_HEIGHT_MM <- 12
INTER_PANEL_GAP_MM <- 4
SIZE_LEGEND_HEIGHT_MM <- 26
LEGEND_TEXT_SIZE <- 9*LABEL_SIZE_MULTIPLIER
FIG_WIDTH_MM <- 266
FIG_HEIGHT_MM <- 185

FIGURE_NAME_SUFFIX <- '_aligned_upright'

NAPR_LEGEND_TITLE <- 'NAPR (%)'
SUBTYPE_LEGEND_TITLE <- 'Human infection subtype'
CASE_LEGEND_TITLE <- 'Human cases (n)'
INCIDENCE_LEGEND_TITLE <- 'Cases per 10 million\nperson-years'

NORTH_ARROW_ROTATION_DEG <- 0
NORTH_ARROW_WIDTH_MM <- 6
NORTH_ARROW_HEIGHT_MM <- 13
PNG_DPI <- 600
OUTER_PAD_MM <- 3
LEGEND_COLUMN_MM <- 88
MAP_LEGEND_GAP_MM <- 2
LEGEND_BLOCK_GAP_MM <- 3
TITLE_HEIGHT_MM <- 13
CAPTION_HEIGHT_MM <- 9
SCALE_ROW_HEIGHT_MM <- 10
INSET_HEIGHT_MM <- 47
MAP_PANEL_WIDTH_MM <- FIG_WIDTH_MM-2*OUTER_PAD_MM-LEGEND_COLUMN_MM-MAP_LEGEND_GAP_MM
TITLE_EFFECTIVE_HEIGHT_MM <- if(SHOW_FIGURE_TITLES)TITLE_HEIGHT_MM else PANEL_TAG_HEIGHT_MM
CAPTION_EFFECTIVE_HEIGHT_MM <- if(SHOW_FIGURE_CAPTIONS)CAPTION_HEIGHT_MM else 0
BODY_HEIGHT_MM <- FIG_HEIGHT_MM-2*OUTER_PAD_MM-TITLE_EFFECTIVE_HEIGHT_MM-CAPTION_EFFECTIVE_HEIGHT_MM-SCALE_ROW_HEIGHT_MM
COMBINED_HEIGHT_MM <- 2*OUTER_PAD_MM+if(SHOW_FIGURE_TITLES)10 else 0
COMBINED_HEIGHT_MM <- COMBINED_HEIGHT_MM+
  2*(PANEL_TAG_HEIGHT_MM+BODY_HEIGHT_MM+SCALE_ROW_HEIGHT_MM)+INTER_PANEL_GAP_MM+
  if(SHOW_FIGURE_CAPTIONS)13 else 0

MAP_CRS <- '+proj=aea +lat_1=25 +lat_2=47 +lat_0=0 +lon_0=105 +datum=WGS84 +units=m +no_defs'
MAIN_XLIM <- c(-2750000,2400000); MAIN_YLIM <- c(1800000,6050000)
INSET_XLIM <- c(-150000,2500000); INSET_YLIM <- c(250000,2800000)

NAPR_COLOURS <- c('#EDF7FF','#BDD7EE','#6BAED6','#2879B9','#064273')
INCIDENCE_COLOURS <- c('#FFF7D6','#DDE49B','#A5C975','#529A61','#175A3B')
NAPR_BREAKS <- c(0,20,40,60,80)

MISSING_COLOUR <- '#BDBDBD'
OUTSIDE_COLOUR <- '#E6E6E6'
NEUTRAL_COLOUR <- '#F6F6F3'
BORDER_COLOUR <- '#697176'
BORDER_WIDTH <- .25
CIRCLE_FILL <- '#E8A326'
CIRCLE_BORDER <- '#4C4030'
CIRCLE_ALPHA <- .72
CIRCLE_MAX_MM <- 7
PIE_MAX_RADIUS_M <- 135000

CASE_LEGEND_VALUES <- c(1,5,10,23)

SUBTYPE_COLOURS <- c(H5N6='#332288',H9N2='#44AA99',H5N1='#CC6677',
  H7N9='#AA4499',H3N8='#DDCC77',H10N3='#88CCEE',H10N5='#999933',
  H7N4='#882255',H10N8='#777777')
SUBTYPE_LEGEND_ORDER <- c('H5N6','H9N2','H5N1','H7N9','H3N8','H10N3','H10N5','H7N4','H10N8')
g <- sf::st_transform(sf::st_zm(g,drop=TRUE,what='ZM'),MAP_CRS)
g <- sf::st_make_valid(g)
assert(all(sf::st_is_valid(g))&&!any(sf::st_is_empty(g)),'Map layout or geographic constraint failed','st_make_valid')
g$province_code <- ifelse(grepl('^[0-9]{6}$',as.character(g$adcode)),
                         substr(as.character(g$adcode),1,2),NA_character_)
g$is_study <- !is.na(g$province_code)&g$province_code %in% a$province_code
g$source_name <- g$name
g <- dplyr::left_join(g,a,by='province_code')
study <- g[g$is_study,]
study <- study[match(code,study$province_code),]
positions <- input("spatial_points")
xy <- as.matrix(num(positions,c("x_m","y_m"))[2:3])
positions <- data.frame(province_code=code,x=xy[,1],y=xy[,2])
point_geometry <- sf::st_sfc(lapply(seq_along(code),function(i)sf::st_point(xy[i,])),crs=MAP_CRS)
stopifnot(all(diag(sf::st_intersects(point_geometry,study,sparse=FALSE))))
positive <- which(a$Cases>0)
pairs <- utils::combn(positive,2)
distance <- sqrt((positions$x[pairs[1,]]-positions$x[pairs[2,]])^2+
                 (positions$y[pairs[1,]]-positions$y[pairs[2,]])^2)
root_cases <- sqrt(a$Cases/max(a$Cases))
clearance_radius <- distance/(root_cases[pairs[1,]]+root_cases[pairs[2,]])
assert(all(is.finite(clearance_radius))&&min(clearance_radius)>0,'Map layout or geographic constraint failed','Map layout or geographic constraint failed')

ACTUAL_PIE_RADIUS_M <- min(PIE_MAX_RADIUS_M,.93*min(clearance_radius))

positions$pie_radius_m <- ACTUAL_PIE_RADIUS_M*root_cases
theme_map <- function() {
  ggplot2::theme_void(base_family=FONT_FAMILY,base_size=BASE_SIZE)+
    ggplot2::theme(plot.background=ggplot2::element_rect(fill='white',colour=NA),
      panel.background=ggplot2::element_rect(fill='white',colour=NA),
      plot.margin=ggplot2::margin(0,0,SCALE_ROW_HEIGHT_MM,0,unit='mm'),
      legend.position='right',legend.title=ggplot2::element_text(size=LEGEND_TITLE_SIZE,face='bold',hjust=0),
      legend.text=ggplot2::element_text(size=LEGEND_TEXT_SIZE),
      legend.box='vertical',legend.box.just='left',
      legend.spacing.y=grid::unit(3,'mm'),legend.margin=ggplot2::margin(0,0,0,0),
      legend.key.width=grid::unit(3.5,'mm'),legend.key.height=grid::unit(3.7,'mm'))
}
map_coord <- function(inset=FALSE) {
  ggplot2::coord_sf(crs=sf::st_crs(MAP_CRS),
    xlim=if(inset)INSET_XLIM else MAIN_XLIM,
    ylim=if(inset)INSET_YLIM else MAIN_YLIM,
    expand=FALSE,datum=NA,clip='off')
}
napr_scale <- function()ggplot2::scale_fill_gradientn(colours=NAPR_COLOURS,
  limits=c(0,max(a$NAPR,na.rm=TRUE)),breaks=NAPR_BREAKS,
  name=NAPR_LEGEND_TITLE,na.value=MISSING_COLOUR,
  guide=ggplot2::guide_colourbar(order=1,direction='horizontal',title.position='top',display='rectangles',
    barheight=grid::unit(4,'mm'),barwidth=grid::unit(40,'mm')))
incidence_scale <- function()ggplot2::scale_fill_gradientn(colours=INCIDENCE_COLOURS,

  limits=c(0,max(a$Incidence_10M,na.rm=TRUE)),
  breaks=c(0,.2,.4,.6,max(a$Incidence_10M,na.rm=TRUE)),
  labels=function(x)formatC(x,format='f',digits=2),
  name=INCIDENCE_LEGEND_TITLE,na.value=MISSING_COLOUR,
  guide=ggplot2::guide_colourbar(order=1,title.position='top',display='rectangles',
    theme=ggplot2::theme(legend.title=ggplot2::element_text(margin=ggplot2::margin(b=6,unit='mm'))),
    barheight=grid::unit(48,'mm'),barwidth=grid::unit(4,'mm')))

clip_for_display <- function(x,inset=FALSE) {
  xx <- if(inset)INSET_XLIM else MAIN_XLIM
  yy <- if(inset)INSET_YLIM else MAIN_YLIM
  box <- sf::st_bbox(c(xmin=xx[1],ymin=yy[1],xmax=xx[2],ymax=yy[2]),crs=sf::st_crs(MAP_CRS))
  withCallingHandlers(sf::st_crop(x,box),warning=function(w) {

    if(grepl('attribute variables',conditionMessage(w),fixed=TRUE))invokeRestart('muffleWarning')
  })
}
display_main <- clip_for_display(g,FALSE)
display_inset <- clip_for_display(g,TRUE)
plain_base <- function(field=NULL,inset=FALSE) {
  display <- if(inset)display_inset else display_main
  display_study <- display[display$is_study,]
  p <- ggplot2::ggplot()+
    ggplot2::geom_sf(data=display[!display$is_study,],fill=OUTSIDE_COLOUR,
                    colour=BORDER_COLOUR,linewidth=BORDER_WIDTH)
  if(is.null(field)) {
    p <- p+ggplot2::geom_sf(data=display_study,fill=NEUTRAL_COLOUR,
                           colour=BORDER_COLOUR,linewidth=BORDER_WIDTH)
  } else {
    p <- p+ggplot2::geom_sf(data=display_study,ggplot2::aes(fill=.data[[field]]),
                           colour=BORDER_COLOUR,linewidth=BORDER_WIDTH)+
      if(field=='NAPR')napr_scale() else incidence_scale()
  }
  p+map_coord(inset)+theme_map()
}
north_style <- function() {

  grid::grobTree(
    grid::polygonGrob(x=c(.5,.12,.5),y=c(.73,.06,.25),
                     gp=grid::gpar(fill='white',col='black',lwd=.65)),
    grid::polygonGrob(x=c(.5,.5,.88),y=c(.73,.25,.06),
                     gp=grid::gpar(fill='black',col='black',lwd=.65)),
    grid::textGrob('N',x=.5,y=.90,
                  gp=grid::gpar(fontfamily=FONT_FAMILY,fontsize=9,col='black')))
}
main_annotations <- function()list(
  ggspatial::annotation_north_arrow(location='tl',which_north='grid',rotation=NORTH_ARROW_ROTATION_DEG,
    pad_x=grid::unit(2.5,'mm'),pad_y=grid::unit(2,'mm'),
    height=grid::unit(NORTH_ARROW_HEIGHT_MM,'mm'),width=grid::unit(NORTH_ARROW_WIDTH_MM,'mm'),style=north_style()),

  ggspatial::annotation_scale(location='bl',width_hint=.23,
    pad_x=grid::unit(3,'mm'),pad_y=grid::unit(-6,'mm'),height=grid::unit(1.8,'mm'),
    text_cex=.72*SCALE_TEXT_MULTIPLIER,text_family=FONT_FAMILY))
make_incidence_map <- function()plain_base('Incidence_10M')+main_annotations()
make_inset <- function(field=NULL) {
  p <- plain_base(field,TRUE)
  p+ggplot2::theme(legend.position='none',plot.margin=ggplot2::margin(1,1,1,1),
    panel.border=ggplot2::element_rect(fill=NA,colour='#737373',linewidth=.3))+
    ggplot2::labs(title=if(SHOW_INSET_TITLE)INSET_TITLE_TEXT else NULL)+
    ggplot2::theme(plot.title=ggplot2::element_text(size=INSET_TITLE_SIZE,family=FONT_FAMILY,hjust=.5,margin=ggplot2::margin(b=1)))
}

extract_legend <- function(p) {
  gt <- ggplot2::ggplotGrob(p)
  i <- which(gt$layout$name=='guide-box-right')
  if(!length(i)||inherits(gt$grobs[[i]],'zeroGrob'))stop('Map layout or geographic constraint failed')
  box <- gt$grobs[[i]]

  inner <- which(box$layout$name=='guides')
  if(length(inner)==1L)box$grobs[[inner]] else box
}

left_align_legend <- function(g) {
  if(!inherits(g,'gtable'))return(g)
  w <- grid::convertWidth(grid::grobWidth(g),'mm',valueOnly=TRUE)
  h <- grid::convertHeight(grid::grobHeight(g),'mm',valueOnly=TRUE)
  assert(w<=LEGEND_COLUMN_MM+.01,'Map layout or geographic constraint failed','Map layout or geographic constraint failed',
         expected=paste0('<=',LEGEND_COLUMN_MM,'mm'),observed=round(w,3))
  grid::grobTree(g,vp=grid::viewport(x=0,y=1,just=c('left','top'),
    width=grid::unit(w,'mm'),height=grid::unit(h,'mm')))
}
blank_grob <- function()grid::nullGrob()
size_legend_grob <- function() {

  max_radius_mm <- ACTUAL_PIE_RADIUS_M/diff(MAIN_XLIM)*MAP_PANEL_WIDTH_MM
  radii <- max_radius_mm*sqrt(CASE_LEGEND_VALUES/max(a$Cases))
  xx <- (seq_along(CASE_LEGEND_VALUES)-.5)/length(CASE_LEGEND_VALUES)
  grid::grobTree(
    grid::textGrob(CASE_LEGEND_TITLE,x=0,y=grid::unit(1,'npc')-grid::unit(3.5,'mm'),just='left',
                  gp=grid::gpar(fontfamily=FONT_FAMILY,fontsize=LEGEND_TITLE_SIZE,fontface='bold')),
    grid::circleGrob(x=grid::unit(xx,'npc'),y=grid::unit(12.5,'mm'),r=grid::unit(radii,'mm'),
                    gp=grid::gpar(fill='white',col=CIRCLE_BORDER,lwd=.65)),
    grid::textGrob(as.character(CASE_LEGEND_VALUES),x=grid::unit(xx,'npc'),y=grid::unit(3.3,'mm'),
                  gp=grid::gpar(fontfamily=FONT_FAMILY,fontsize=LEGEND_TEXT_SIZE)))
}
right_column <- function(legend_blocks,inset,block_heights=NULL) {

  hs <- if(is.null(block_heights))vapply(legend_blocks,function(x)
    grid::convertHeight(grid::grobHeight(x),'mm',valueOnly=TRUE),numeric(1)) else block_heights
  spaced_heights <- hs
  if(length(hs)>1)spaced_heights[seq_len(length(hs)-1)] <- hs[seq_len(length(hs)-1)]+LEGEND_BLOCK_GAP_MM
  required <- sum(spaced_heights)+INSET_HEIGHT_MM+2
  assert(required<=BODY_HEIGHT_MM+.01,'Map layout or geographic constraint failed','Map layout or geographic constraint failed',
         expected=paste0('<=',BODY_HEIGHT_MM,' mm'),observed=round(required,3))
  rt <- gtable::gtable(widths=grid::unit(LEGEND_COLUMN_MM,'mm'),
    heights=grid::unit(c(spaced_heights,BODY_HEIGHT_MM-sum(spaced_heights)-INSET_HEIGHT_MM,INSET_HEIGHT_MM),'mm'))
  for(i in seq_along(legend_blocks))rt <- gtable::gtable_add_grob(rt,left_align_legend(legend_blocks[[i]]),t=i,l=1,clip='off')

  inset_grob <- grid::grobTree(ggplot2::ggplotGrob(inset),
    vp=grid::viewport(x=0,y=0,just=c('left','bottom'),
      width=grid::unit(INSET_WIDTH_MM,'mm'),height=grid::unit(INSET_HEIGHT_MM,'mm')))
  rt <- gtable::gtable_add_grob(rt,inset_grob,t=length(hs)+2,l=1,clip='off')
  rt
}
title_grob <- function(title,subtitle=NULL) {
  if(!SHOW_FIGURE_TITLES) {

    tag <- if(grepl('^[AB][[:space:]]',title))substr(title,1,1) else ''
    if(tag=='')return(blank_grob())
    return(grid::textGrob(tag,x=0,y=.5,just='left',
      gp=grid::gpar(fontfamily=FONT_FAMILY,fontsize=PANEL_TAG_SIZE,fontface='bold')))
  }
  grid::grobTree(
    grid::textGrob(title,x=0,y=if(is.null(subtitle)).5 else .73,just='left',
      gp=grid::gpar(fontfamily=FONT_FAMILY,fontsize=12,fontface='bold')),
    if(is.null(subtitle))blank_grob() else grid::textGrob(subtitle,x=0,y=.22,just='left',
      gp=grid::gpar(fontfamily=FONT_FAMILY,fontsize=9,col='#444444')))
}
caption_grob <- function(text) {

  if(!SHOW_FIGURE_CAPTIONS)return(blank_grob())
  grid::textGrob(text,x=0,y=.5,just='left',
    gp=grid::gpar(fontfamily=FONT_FAMILY,fontsize=8,lineheight=1.1,col='#404040'))
}
make_parts <- function(p,field,legend_blocks=NULL,block_heights=NULL) {

  capture <- ragg::agg_capture(width=FIG_WIDTH_MM,height=FIG_HEIGHT_MM,units='mm',res=PNG_DPI)
  on.exit(grDevices::dev.off(),add=TRUE)
  if(is.null(legend_blocks))legend_blocks <- list(extract_legend(p))
  if(is.null(block_heights))block_heights <- vapply(legend_blocks,function(x)
    grid::convertHeight(grid::grobHeight(x),'mm',valueOnly=TRUE),numeric(1))
  main <- ggplot2::ggplotGrob(p+ggplot2::theme(legend.position='none'))
  right <- right_column(legend_blocks,make_inset(field),block_heights)
  list(main=main,right=right)
}
make_frame <- function(parts,title,caption) {
  gt <- gtable::gtable(
    widths=grid::unit(c(OUTER_PAD_MM,MAP_PANEL_WIDTH_MM,MAP_LEGEND_GAP_MM,
                       LEGEND_COLUMN_MM,OUTER_PAD_MM),'mm'),
    heights=grid::unit(c(OUTER_PAD_MM,TITLE_EFFECTIVE_HEIGHT_MM,BODY_HEIGHT_MM,
                        SCALE_ROW_HEIGHT_MM,CAPTION_EFFECTIVE_HEIGHT_MM,OUTER_PAD_MM),'mm'))
  gt <- gtable::gtable_add_grob(gt,title_grob(title,'2019-2023 | 31 provinces | 136 human cases'),t=2,l=2,r=4,clip='off')
  gt <- gtable::gtable_add_grob(gt,parts$main,t=3,b=4,l=2,clip='off')
  gt <- gtable::gtable_add_grob(gt,parts$right,t=3,l=4,clip='off')
  gtable::gtable_add_grob(gt,caption_grob(caption),t=5,l=2,r=4,clip='off')
}
pie_data <- dplyr::left_join(
  dplyr::select(a,province_code,Province,region,Cases,dplyr::all_of(SUBTYPES)),
  dplyr::select(positions,province_code,x,y,pie_radius_m),by='province_code')
pie_data$radius <- pie_data$pie_radius_m
pie_data$no_cases <- pie_data$Cases==0
for(f in SUBTYPES) {
  fraction <- rep(NA_real_,nrow(pie_data)); ii <- pie_data$Cases>0
  fraction[ii] <- pie_data[[f]][ii]/pie_data$Cases[ii]
  pie_data[[paste0(f,'_proportion')]] <- fraction
}
positive_pies <- pie_data[pie_data$Cases>0,]
make_pie_map <- function(use_napr) {
  p <- plain_base(if(use_napr)'NAPR' else NULL)
  if(use_napr)p <- p+ggnewscale::new_scale_fill()
  p+scatterpie::geom_scatterpie(data=positive_pies,
      ggplot2::aes(x=x,y=y,r=radius),cols=SUBTYPES,
      colour='#4B4640',linewidth=.16,alpha=1)+
    ggplot2::scale_fill_manual(values=SUBTYPE_COLOURS,limits=SUBTYPE_LEGEND_ORDER,
      breaks=SUBTYPE_LEGEND_ORDER,drop=FALSE,name=SUBTYPE_LEGEND_TITLE,
      guide=ggplot2::guide_legend(order=2,ncol=2,byrow=TRUE))+
    main_annotations()
}

make_pie_legends <- function() {
  capture <- ragg::agg_capture(width=FIG_WIDTH_MM,height=FIG_HEIGHT_MM,units='mm',res=PNG_DPI)
  on.exit(grDevices::dev.off(),add=TRUE)
  napr <- extract_legend(plain_base('NAPR'))
  keys <- data.frame(subtype=factor(SUBTYPE_LEGEND_ORDER,levels=SUBTYPE_LEGEND_ORDER),x=1,y=seq_len(9))
  template <- ggplot2::ggplot(keys,ggplot2::aes(x,y,fill=subtype))+
    ggplot2::geom_tile()+
    ggplot2::scale_fill_manual(values=SUBTYPE_COLOURS,limits=SUBTYPE_LEGEND_ORDER,
      breaks=SUBTYPE_LEGEND_ORDER,drop=FALSE,name=SUBTYPE_LEGEND_TITLE,
      guide=ggplot2::guide_legend(ncol=2,byrow=TRUE))+
    theme_map()
  subtype <- extract_legend(template)
  heights <- c(grid::convertHeight(grid::grobHeight(napr),'mm',valueOnly=TRUE),
               grid::convertHeight(grid::grobHeight(subtype),'mm',valueOnly=TRUE),SIZE_LEGEND_HEIGHT_MM)
  list(napr=napr,subtype=subtype,size=size_legend_grob(),heights=heights)
}
legends <- make_pie_legends()
p_pie_A <- make_pie_map(TRUE)
parts_S1A <- make_parts(p_pie_A,'NAPR',
                       list(legends$napr,legends$subtype,legends$size),legends$heights)

save_map(make_frame(parts_S1A,"A ",""),"Figure_2")
save_map(make_frame(make_parts(make_incidence_map(),"Incidence_10M"),"B ",""),"Figure_S3")
# Recover the publication grid and clip to the 31 study jurisdictions.
KDE_GRID_M <- 40000
GRAPH_OUTCOMES <- c("NAPR","Incidence_10M")
FONT_FAMILY <- 'Arial'; BASE_SIZE <- 10
LEGEND_TITLE_SIZE <- 20; LEGEND_TEXT_SIZE <- 18; PANEL_TAG_SIZE <- 24

MAP_PANEL_WIDTH_MM <- 145; LEGEND_COLUMN_MM <- 62
OUTER_PAD_MM <- 3; PANEL_GAP_MM <- 12; MAP_LEGEND_GAP_MM <- 7
FIG_HEIGHT_MM <- 170; PANEL_TAG_HEIGHT_MM <- 12; SCALE_ROW_HEIGHT_MM <- 10

FIG_WIDTH_MM <- 2*OUTER_PAD_MM + PANEL_GAP_MM +
  2*(MAP_PANEL_WIDTH_MM + MAP_LEGEND_GAP_MM + LEGEND_COLUMN_MM)
INSET_WIDTH_MM <- 50; INSET_HEIGHT_MM <- 47; INSET_BOTTOM_PAD_MM <- 6
NORTH_ARROW_WIDTH_MM <- 6; NORTH_ARROW_HEIGHT_MM <- 13; NORTH_ARROW_ROTATION_DEG <- 0
SCALE_TEXT_MULTIPLIER <- 2
PNG_DPI <- 600; TIFF_DPI <- 600
MAP_CRS <- '+proj=aea +lat_1=25 +lat_2=47 +lat_0=0 +lon_0=105 +datum=WGS84 +units=m +no_defs'
MAIN_XLIM <- c(-2750000,2400000); MAIN_YLIM <- c(1800000,6050000)
INSET_XLIM <- c(-150000,2500000); INSET_YLIM <- c(250000,2800000)
BORDER_COLOUR <- '#697176'; BORDER_WIDTH <- .25
OUTSIDE_COLOUR <- '#E6E6E6'; NEUTRAL_COLOUR <- '#F6F6F3'; MISSING_COLOUR <- '#BDBDBD'

KDE_COLOURS <- c('#22A884','#7AD151','#FDE725','#FDAE61','#F46D43','#D73027')
KDE_COLOUR_STOPS <- c(0,.18,.40,.65,.85,1)
LISA_COLOURS <- c(HH='#B2182B',LL='#2166AC',HL='#EF8A62',LH='#67A9CF',NS='#EFEFEF')
GISTAR_COLOURS <- c('Hot spot'='#B2182B','Cold spot'='#2166AC','Not significant'='#EFEFEF')
KDE_LEGEND_TITLES <- c(NAPR='NAPR KDE',Incidence_10M='Incidence KDE')

ELLIPSE_COLOURS <- c(NAPR='#1265BD',Incidence_10M='#DD551B')
SDE_FILL_ALPHA <- .16; SDE_OUTLINE_MM <- 1.0
SDE_LEGEND_LABELS <- c(NAPR='NAPR ellipse',Incidence_10M='Incidence ellipse')
SDE_FIG_WIDTH_MM <- 266; SDE_FIG_HEIGHT_MM <- 185; SDE_MAP_WIDTH_MM <- 170
SDE_LEGEND_TOP_MM <- 15
SDE_LEGEND_WIDTH_MM <- SDE_FIG_WIDTH_MM-2*OUTER_PAD_MM-SDE_MAP_WIDTH_MM-MAP_LEGEND_GAP_MM
bb<-sf::st_bbox(c(xmin=MAIN_XLIM[1],xmax=max(MAIN_XLIM[2],INSET_XLIM[2]),
 ymin=INSET_YLIM[1],ymax=MAIN_YLIM[2]),crs=sf::st_crs(MAP_CRS))
grid_geom<-sf::st_make_grid(sf::st_as_sfc(bb),cellsize=KDE_GRID_M,square=TRUE,what='polygons')
grid_xy<-sf::st_coordinates(sf::st_centroid(grid_geom))
country<-sf::st_union(sf::st_geometry(study))
keep<-lengths(sf::st_intersects(grid_geom,country))>0
grid_cells<-sf::st_sf(cell_id=which(keep),geometry=grid_geom[keep])

kde_cells<-capture_warnings(sf::st_intersection(grid_cells,country),'KDE display clipping')
kde_cells<-kde_cells[!sf::st_is_empty(kde_cells),]

for(o in GRAPH_OUTCOMES){
 z <- result(paste0("spatial/kde_",o))
 stopifnot(max(abs(grid_xy-as.matrix(z[1:2])))<.01)
 kde_cells[[o]] <- z$density[kde_cells$cell_id]
}
sde_sf <- sf::st_sf(Outcome=GRAPH_OUTCOMES,geometry=sf::st_sfc(lapply(GRAPH_OUTCOMES,function(o)
 sf::st_polygon(list(as.matrix(result(paste0("spatial/ellipse_",o)))))),crs=MAP_CRS))
centre_sf <- sf::st_as_sf(result("spatial/ellipses"),coords=c("Mean_x_m","Mean_y_m"),crs=MAP_CRS)
loc <- subset(result("spatial/local"),k==5)
loc$Outcome <- ifelse(loc$Indicator=="NAPR","NAPR","Incidence_10M")
lisa_results <- transform(loc,Cluster_type=LISA)
gistar_results <- transform(loc,Cluster_type=unname(c(Hot="Hot spot",Cold="Cold spot",NS="Not significant")[GiStar]))
figures <- list()
theme_map <- function()ggplot2::theme_void(base_family=FONT_FAMILY,base_size=BASE_SIZE)+
 ggplot2::theme(plot.background=ggplot2::element_rect(fill='white',colour=NA),
 panel.background=ggplot2::element_rect(fill='white',colour=NA),
 plot.margin=ggplot2::margin(0,0,SCALE_ROW_HEIGHT_MM,0,unit='mm'),legend.position='right',
 legend.title=ggplot2::element_text(size=LEGEND_TITLE_SIZE,face='bold',hjust=0),
 legend.text=ggplot2::element_text(size=LEGEND_TEXT_SIZE),legend.box='vertical',legend.box.just='left',
 legend.spacing.y=grid::unit(3,'mm'),legend.margin=ggplot2::margin(0,0,0,0),
 legend.key.width=grid::unit(3.5,'mm'),legend.key.height=grid::unit(4.6,'mm'))
map_coord <- function(inset=FALSE)ggplot2::coord_sf(crs=sf::st_crs(MAP_CRS),
 xlim=if(inset)INSET_XLIM else MAIN_XLIM,ylim=if(inset)INSET_YLIM else MAIN_YLIM,
 expand=FALSE,datum=NA,clip='off')
clip_display <- function(x,inset=FALSE) {
 xx<-if(inset)INSET_XLIM else MAIN_XLIM;yy<-if(inset)INSET_YLIM else MAIN_YLIM
 b<-sf::st_bbox(c(xmin=xx[1],ymin=yy[1],xmax=xx[2],ymax=yy[2]),crs=sf::st_crs(MAP_CRS))
 suppressWarnings(sf::st_crop(x,b))
}
display <- list(main=clip_display(g),inset=clip_display(g,TRUE))
kde_display <- list(main=clip_display(kde_cells),inset=clip_display(kde_cells,TRUE))
for(nm in names(kde_display)) {
 d<-kde_display[[nm]];dimensional<-sf::st_dimension(d)

 kde_display[[nm]]<-d[dimensional==2L,]
}

north_style <- function()grid::grobTree(
 grid::polygonGrob(x=c(.5,.12,.5),y=c(.73,.06,.25),gp=grid::gpar(fill='white',col='black',lwd=.65)),
 grid::polygonGrob(x=c(.5,.5,.88),y=c(.73,.25,.06),gp=grid::gpar(fill='black',col='black',lwd=.65)),
 grid::textGrob('N',x=.5,y=.90,gp=grid::gpar(fontfamily=FONT_FAMILY,fontsize=9,col='black')))
main_annotations <- function()list(
 ggspatial::annotation_north_arrow(location='tl',which_north='grid',rotation=NORTH_ARROW_ROTATION_DEG,
  pad_x=grid::unit(2.5,'mm'),pad_y=grid::unit(2,'mm'),height=grid::unit(NORTH_ARROW_HEIGHT_MM,'mm'),
  width=grid::unit(NORTH_ARROW_WIDTH_MM,'mm'),style=north_style()),
 ggspatial::annotation_scale(location='bl',width_hint=.23,pad_x=grid::unit(3,'mm'),
  pad_y=grid::unit(-6,'mm'),height=grid::unit(1.8,'mm'),text_cex=.72*SCALE_TEXT_MULTIPLIER,text_family=FONT_FAMILY))
base_map <- function(inset=FALSE,study_fill=TRUE) {
 dd<-display[[if(inset)'inset'else'main']]
 p<-ggplot2::ggplot()+ggplot2::geom_sf(data=dd[!dd$is_study,],fill=OUTSIDE_COLOUR,
  colour=BORDER_COLOUR,linewidth=BORDER_WIDTH)
 if(study_fill)p<-p+ggplot2::geom_sf(data=dd[dd$is_study,],fill=NEUTRAL_COLOUR,
  colour=BORDER_COLOUR,linewidth=BORDER_WIDTH)
 p+theme_map()
}
finish_map <- function(p,inset=FALSE) {

 p<-p+map_coord(inset)+theme_map()
 if(inset)p+ggplot2::theme(legend.position='none',plot.margin=ggplot2::margin(1,1,1,1),
  panel.border=ggplot2::element_rect(fill=NA,colour='#737373',linewidth=.3))+ggplot2::labs(title=NULL)
 else p+main_annotations()
}
extract_legend <- function(p) {
 gt<-capture_warnings(ggplot2::ggplotGrob(p),'legend extraction');idx<-which(gt$layout$name=='guide-box-right')
 assert(length(idx)==1&&!inherits(gt$grobs[[idx]],'zeroGrob'),'Map layout or geographic constraint failed','ggplotGrob')
 box<-gt$grobs[[idx]];j<-which(box$layout$name=='guides')
 if(length(j)==1)box$grobs[[j]]else box
}
left_anchor <- function(g,h=NULL,column_width_mm=LEGEND_COLUMN_MM) {
 if(!inherits(g,'gtable'))return(g)
 w<-grid::convertWidth(grid::grobWidth(g),'mm',valueOnly=TRUE)
 if(is.null(h))h<-grid::convertHeight(grid::grobHeight(g),'mm',valueOnly=TRUE)
 assert(w<=column_width_mm+.01,'Map layout or geographic constraint failed','Map layout or geographic constraint failed',expected=column_width_mm,observed=w)
 grid::grobTree(g,vp=grid::viewport(x=0,y=1,just=c('left','top'),width=grid::unit(w,'mm'),height=grid::unit(h,'mm')))
}
kde_scale <- function(o) {
 mx <- max(kde_cells[[o]])
 label <- KDE_LEGEND_TITLES[[o]]
 ggplot2::scale_fill_gradientn(colours=KDE_COLOURS,values=KDE_COLOUR_STOPS,
 limits=c(0,mx),breaks=seq(0,mx,length.out=3),
 labels=function(x)formatC(x,format='f',digits=2),name=paste0(label,'\n(per million km²)'),
 guide=ggplot2::guide_colourbar(direction='horizontal',title.position='top',display='rectangles',
  barwidth=grid::unit(40,'mm'),barheight=grid::unit(4,'mm')))
}
kde_map <- function(o,inset=FALSE) {
 dd<-display[[if(inset)'inset'else'main']];cc<-kde_display[[if(inset)'inset'else'main']]

 p<-base_map(inset,FALSE)+ggplot2::geom_sf(data=cc,
   ggplot2::aes(fill=.data[[o]],colour=ggplot2::after_scale(fill)),linewidth=.08)+
  kde_scale(o)+ggplot2::geom_sf(data=dd[dd$is_study,],fill=NA,colour=BORDER_COLOUR,linewidth=BORDER_WIDTH)
 finish_map(p,inset)
}
sde_map <- function(inset=FALSE) {
 ell <- clip_display(sde_sf,inset)

 borders <- sde_sf
 sf::st_geometry(borders) <- sf::st_boundary(sf::st_geometry(sde_sf))
 borders <- clip_display(borders,inset)
 centres <- clip_display(centre_sf,inset)
 pts <- clip_display(sf::st_sf(positions,geometry=point_geometry),inset)
 ellipse_fills <- grDevices::adjustcolor(ELLIPSE_COLOURS,alpha.f=SDE_FILL_ALPHA)
 names(ellipse_fills) <- names(ELLIPSE_COLOURS)

 p <- base_map(inset)+
   ggplot2::geom_sf(data=ell,ggplot2::aes(fill=Outcome),colour=NA)+
   ggplot2::geom_sf(data=pts,shape=16,size=1.1,colour='#8C8C8C')+
   ggplot2::geom_sf(data=borders,ggplot2::aes(colour=Outcome),linewidth=SDE_OUTLINE_MM)+
   ggplot2::geom_sf(data=centres,ggplot2::aes(colour=Outcome),shape=3,size=4,stroke=1.0)+
   ggplot2::scale_fill_manual(values=ellipse_fills,guide='none')+
   ggplot2::scale_colour_manual(values=ELLIPSE_COLOURS,guide='none')
 finish_map(p,inset)
}
LISA_LABELS<-c(HH='HH: High-High',LL='LL: Low-Low',HL='HL: High-Low',LH='LH: Low-High',NS='Not significant')
category_scale <- function(kind) {
 co<-if(kind=='LISA')LISA_COLOURS else GISTAR_COLOURS
 ggplot2::scale_fill_manual(values=co,limits=names(co),breaks=names(co),drop=FALSE,
  labels=if(kind=='LISA')LISA_LABELS else names(co),
  name=if(kind=='LISA')'Local Moran I\n(FDR q < 0.05)'else'Getis-Ord Gi*\n(FDR q < 0.05)',
  guide=ggplot2::guide_legend(ncol=1,byrow=TRUE))
}
category_map <- function(kind,o,inset=FALSE) {
 dd<-display[[if(inset)'inset'else'main']];ss<-dd[dd$is_study,]
 res<-if(kind=='LISA')lisa_results else gistar_results;res<-res[res$Outcome==o,]
 ss$Cluster_type<-res$Cluster_type[match(ss$province_code,res$province_code)]
 assert(!anyNA(ss$Cluster_type),'Map layout or geographic constraint failed','Map layout or geographic constraint failed')
 p<-base_map(inset,FALSE)+ggplot2::geom_sf(data=ss,ggplot2::aes(fill=.data$Cluster_type),
  colour=BORDER_COLOUR,linewidth=BORDER_WIDTH)+category_scale(kind)
 finish_map(p,inset)
}
category_legend <- function(kind) {
 lev<-names(if(kind=='LISA')LISA_COLOURS else GISTAR_COLOURS)
 dd<-data.frame(x=1,y=seq_along(lev),category=factor(lev,levels=lev))
 extract_legend(ggplot2::ggplot(dd,ggplot2::aes(x,y,fill=category))+ggplot2::geom_tile()+category_scale(kind)+theme_map())
}
sde_legend <- function() {
 h<-45;yy<-h-c(14,22,30,38)
 gs<-list(grid::textGrob('Spatial summary',x=0,y=grid::unit(h-4,'mm'),just='left',
  gp=grid::gpar(fontfamily=FONT_FAMILY,fontsize=LEGEND_TITLE_SIZE,fontface='bold')))
 for(k in 1:2)gs[[length(gs)+1L]]<-grid::polygonGrob(
  x=grid::unit(4+2.6*cos(seq(0,2*pi,length.out=101)),'mm'),
  y=grid::unit(yy[k]+1.4*sin(seq(0,2*pi,length.out=101)),'mm'),
  gp=grid::gpar(fill=NA,col=ELLIPSE_COLOURS[k],lwd=1.4))
 gs[[length(gs)+1L]] <- grid::segmentsGrob(
  x0=grid::unit(c(0.9,2.4,5.1,6.6),'mm'),x1=grid::unit(c(3.9,2.4,8.1,6.6),'mm'),
  y0=grid::unit(yy[3]+c(0,-1.5,0,-1.5),'mm'),y1=grid::unit(yy[3]+c(0,1.5,0,1.5),'mm'),
  gp=grid::gpar(col=rep(ELLIPSE_COLOURS,each=2),lwd=1.4))
 gs[[length(gs)+1L]]<-grid::circleGrob(x=grid::unit(4,'mm'),y=grid::unit(yy[4],'mm'),r=grid::unit(.7,'mm'),
  gp=grid::gpar(fill='#8C8C8C',col=NA))
 gs[[length(gs)+1L]]<-grid::textGrob(c(unname(SDE_LEGEND_LABELS),'Weighted centres','Province point'),
  x=grid::unit(10,'mm'),y=grid::unit(yy,'mm'),just='left',
  gp=grid::gpar(fontfamily=FONT_FAMILY,fontsize=LEGEND_TEXT_SIZE))
 do.call(grid::grobTree,gs)
}
make_spatial_figure <- function(maps,insets,legends,
                                map_width_mm=MAP_PANEL_WIDTH_MM,
                                legend_width_mm=LEGEND_COLUMN_MM,
                                height_mm=FIG_HEIGHT_MM,
                                legend_top_mm=0) {

 n_panels <- length(maps)
 tag_height <- if (n_panels>1L) PANEL_TAG_HEIGHT_MM else 0
 body_height <- height_mm-2*OUTER_PAD_MM-tag_height-SCALE_ROW_HEIGHT_MM
 widths <- c(OUTER_PAD_MM,rep(c(map_width_mm,MAP_LEGEND_GAP_MM,legend_width_mm,PANEL_GAP_MM),n_panels))
 widths[length(widths)] <- OUTER_PAD_MM
 ragg::agg_capture(width=sum(widths),height=height_mm,units='mm',res=PNG_DPI)
 on.exit(grDevices::dev.off(),add=TRUE)
 gt <- gtable::gtable(
   widths=grid::unit(widths,'mm'),
   heights=grid::unit(c(OUTER_PAD_MM,tag_height,body_height,SCALE_ROW_HEIGHT_MM,OUTER_PAD_MM),'mm'))
 for (k in seq_len(n_panels)) {
   map_col <- 4*k-2
   side_col <- 4*k
   if (n_panels>1L) {
     tag <- grid::textGrob(LETTERS[k],x=0,y=.5,just='left',
       gp=grid::gpar(fontfamily=FONT_FAMILY,fontsize=PANEL_TAG_SIZE,fontface='bold'))
     gt <- gtable::gtable_add_grob(gt,tag,t=2,l=map_col,clip='off')
   }
   main <- capture_warnings(ggplot2::ggplotGrob(maps[[k]]+ggplot2::theme(legend.position='none')),
                            paste('main panel',k))
   gt <- gtable::gtable_add_grob(gt,main,t=3,b=4,l=map_col,clip='off')

   legend <- legends[[k]]
   h <- if (inherits(legend,'gtable')) {
     grid::convertHeight(grid::grobHeight(legend),'mm',valueOnly=TRUE)
   } else if (is.null(legend)) 0 else 45
   spacer <- body_height-legend_top_mm-h-INSET_HEIGHT_MM-INSET_BOTTOM_PAD_MM
   assert(spacer>=4,
            'Map layout or geographic constraint failed',paste('Map layout or geographic constraint failed',LETTERS[k]))
   right <- gtable::gtable(widths=grid::unit(legend_width_mm,'mm'),
     heights=grid::unit(c(legend_top_mm,h,spacer,INSET_HEIGHT_MM,INSET_BOTTOM_PAD_MM),'mm'))
   if (!is.null(legend)) {
     right <- gtable::gtable_add_grob(right,left_anchor(legend,h,legend_width_mm),t=2,l=1,clip='off')
   }
   inset <- capture_warnings(ggplot2::ggplotGrob(insets[[k]]),paste('inset',k))
   inset_grob <- grid::grobTree(inset,vp=grid::viewport(
     x=0,y=0,just=c('left','bottom'),width=grid::unit(INSET_WIDTH_MM,'mm'),
     height=grid::unit(INSET_HEIGHT_MM,'mm')))
   right <- gtable::gtable_add_grob(right,inset_grob,t=4,l=1,clip='off')
   gt <- gtable::gtable_add_grob(gt,right,t=3,l=side_col,clip='off')
 }
 gt
}
kde_panels <- lapply(GRAPH_OUTCOMES,kde_map)
figures$KDE <- make_spatial_figure(
 kde_panels,lapply(GRAPH_OUTCOMES,kde_map,inset=TRUE),lapply(kde_panels,extract_legend))
figures$SDE <- make_spatial_figure(
 list(sde_map()),list(sde_map(TRUE)),list(sde_legend()),
 map_width_mm=SDE_MAP_WIDTH_MM,legend_width_mm=SDE_LEGEND_WIDTH_MM,height_mm=SDE_FIG_HEIGHT_MM,
 legend_top_mm=SDE_LEGEND_TOP_MM)

save_map(figures$KDE,"Figure_S5")
save_map(figures$SDE,"Figure_S6",266,185)
for(kind in c("LISA","GiStar")){
 fig <- make_spatial_figure(
  lapply(GRAPH_OUTCOMES,function(o)category_map(kind,o)),
  lapply(GRAPH_OUTCOMES,function(o)category_map(kind,o,TRUE)),list(NULL,category_legend(kind)))

 save_map(fig,if(kind=="LISA")"Figure_3" else "Figure_4")
}
COLORS <- c("1"="#91CCC0", "2"="#F7AC53", "3"="#B5CE4E", "4"="#C7C1DE")
Z_COLORS <- c("#284F87", "#FAFAFA", "#9D2335")
BORDER <- "#566069"
FONT <- "Arial"
PNG_DPI <- 600
LABELS <- c("NAPR", "Log1p human\nincidence", "Mean monthly\nprecipitation",
            "Population\ndensity", "Poultry\nconsumption\nper capita", "Beds per\n10,000 residents")
COMPACT_LABELS <- c("NAPR", "Log1p human\nincidence", "Mean monthly\nprecipitation",
                    "Population\ndensity", "Poultry\nconsumption\nper capita", "Beds per\n10,000\nresidents")
MAP_CRS <- "+proj=aea +lat_1=25 +lat_2=47 +lat_0=0 +lon_0=105 +datum=WGS84 +units=m +no_defs"
MAIN_X <- c(-2750000, 2400000); MAIN_Y <- c(1800000, 6050000)
INSET_X <- c(-150000, 2500000); INSET_Y <- c(250000, 2800000)

library(ggplot2)
library(grid)
library(gtable)

provinces <- result("descriptive/provincial")
clusters <- result("clusters/assignments")$X4
z <- as.matrix(result("clusters/standardized")[,-1])
hc <- hclust(dist(z),method="ward.D2")
stopifnot(nrow(z)==31, all(is.finite(z)), identical(as.integer(table(clusters)),c(17L,1L,9L,4L)),
          provinces$Province[which(clusters==2L)]=="Shanghai")
province_order <- order(clusters, match(seq_len(nrow(z)),hc$order))
rows <- expand.grid(row=seq_len(nrow(z)), variable=1:6)
rows$y <- 32-rows$row
rows$z <- z[cbind(province_order[rows$row],rows$variable)]
tags <- data.frame(x=.32,y=31:1,Cluster=factor(clusters[province_order],levels=1:4))
zmax <- ceiling(max(abs(z)))

heatmap <- function(compact=FALSE) {
  pt <- if(compact) 8.8 else 11.5
  axis_font <- element_text(family=FONT,face="bold",colour="black",size=pt,lineheight=.95)
  p <- ggplot(rows,aes(variable,y,fill=z))+
    geom_tile(width=.96,height=.95)+
    scale_fill_gradient2(low=Z_COLORS[1],mid=Z_COLORS[2],high=Z_COLORS[3],midpoint=0,
      limits=c(-zmax,zmax),breaks=c(-zmax,-2.5,0,2.5,zmax),name="Z-score",
      guide=guide_colourbar(display="rectangles",nbin=150,order=1,
        barwidth=unit(if(compact) 40 else 52,"mm"),barheight=unit(2.8,"mm")))+
    geom_point(data=tags,aes(x,y,colour=Cluster),inherit.aes=FALSE,shape=15,size=if(compact) 2.25 else 3.6,
               show.legend=!compact)+
    scale_colour_manual(values=COLORS,breaks=names(COLORS),labels=paste("Cluster",1:4),
                        guide=guide_legend(order=2))+
    scale_x_continuous(breaks=1:6,labels=if(compact) COMPACT_LABELS else LABELS,limits=c(0,6.75),expand=c(0,0))+
    scale_y_continuous(breaks=1:31,labels=rev(provinces$Province[province_order]),expand=expansion(add=.58))+
    labs(x=NULL,y=NULL,tag=if(compact) NULL else "A")+
    theme_minimal(base_family=FONT,base_size=pt)+
    theme(panel.grid=element_blank(),axis.text.x=if(compact)
        element_text(family=FONT,face="bold",colour="black",size=pt,angle=42,hjust=1,vjust=1,lineheight=.93) else axis_font,
      axis.text.y=axis_font,
      legend.position="bottom",legend.box=if(compact) "horizontal" else "vertical",
      legend.box.just="left",legend.title=element_text(face="bold"),
      legend.spacing.y=unit(1.5,"mm"),plot.tag=element_text(face="bold",size=24),
      plot.background=element_rect(fill="white",colour=NA),
      plot.margin=margin(2,2,1,2,unit="mm"))
  p
}

geo <- g
joined <- match(geo$province_code,provinces$province_code)
geo$Cluster <- factor(clusters[joined],levels=1:4)
crop_map <- function(x,y) {
  bbox <- sf::st_bbox(c(xmin=x[1],ymin=y[1],xmax=x[2],ymax=y[2]),crs=sf::st_crs(MAP_CRS))
  suppressWarnings(sf::st_crop(geo,bbox))
}
geo_main <- crop_map(MAIN_X,MAIN_Y)
geo_inset <- crop_map(INSET_X,INSET_Y)
stopifnot(sum(!is.na(geo_main$Cluster))==31)
north_style <- function(s) grobTree(
  polygonGrob(x=c(.5,.12,.5),y=c(.73,.06,.25),gp=gpar(fill="white",col="black",lwd=.65)),
  polygonGrob(x=c(.5,.5,.88),y=c(.73,.25,.06),gp=gpar(fill="black",col="black",lwd=.65)),
  textGrob("N",x=.5,y=.9,gp=gpar(fontfamily=FONT,fontsize=max(7,9*s))))

map_panel <- function(s=1,inset=FALSE) {
  g <- if(inset) geo_inset else geo_main

  p <- ggplot()+
    geom_sf(data=g[is.na(g$Cluster),],fill="#E6E6E6",colour=BORDER,linewidth=.27)+
    geom_sf(data=g[!is.na(g$Cluster),],aes(fill=Cluster),colour=BORDER,linewidth=if(s==1) .29 else .22)+
    scale_fill_manual(values=COLORS,guide="none")+
    coord_sf(crs=sf::st_crs(MAP_CRS),xlim=if(inset) INSET_X else MAIN_X,
      ylim=if(inset) INSET_Y else MAIN_Y,expand=FALSE,datum=NA,clip="off")+
    theme_void(base_family=FONT)+theme(plot.background=element_rect(fill="white",colour=NA),
      plot.margin=if(inset) margin(1,1,1,1,unit="mm") else margin(0,0,10*s,0,unit="mm"))
  if(inset) return(p+theme(panel.border=element_rect(fill=NA,colour="#737373",linewidth=.3)))
  p+ggspatial::annotation_north_arrow(location="tl",which_north="grid",rotation=0,
      pad_x=unit(2.5*s,"mm"),pad_y=unit(2*s,"mm"),height=unit(13*s,"mm"),width=unit(6*s,"mm"),
      style=north_style(s))+
    ggspatial::annotation_scale(location="bl",width_hint=.23,pad_x=unit(3*s,"mm"),
      pad_y=unit(-6*s,"mm"),height=unit(1.8*s,"mm"),text_cex=1.44*s,text_family=FONT)
}

cluster_map <- function(s=1,tag=TRUE,compact=FALSE) {

  y_offsets <- if(compact) 10+seq_len(4)*8 else 12+seq_len(4)*10
  y <- unit(1,"npc")-unit(y_offsets,"mm")
  legend <- grobTree(
    textGrob("Cluster",x=0,y=1,just=c("left","top"),gp=gpar(fontfamily=FONT,fontsize=20,fontface="bold")),
    rectGrob(x=unit(2*s,"mm"),y=y,width=unit(4*s,"mm"),height=unit(4*s,"mm"),
             gp=gpar(fill=COLORS,col=BORDER,lwd=.5)),
    textGrob(paste("Cluster",1:4),x=unit(7*s,"mm"),y=y,just="left",gp=gpar(fontfamily=FONT,fontsize=18)))
  legend_width <- if(compact) 52 else 88
  right <- gtable(widths=unit(legend_width*s,"mm"),heights=unit(c(110,47)*s,"mm"))
  right <- gtable_add_grob(right,legend,t=1,l=1,clip="off")
  inset <- grobTree(ggplotGrob(map_panel(s,TRUE)),
    vp=viewport(x=0,y=0,just=c("left","bottom"),width=unit(50*s,"mm"),height=unit(47*s,"mm")))
  right <- gtable_add_grob(right,inset,t=2,l=1,clip="off")
  gt <- gtable(widths=unit(c(3,170,2,legend_width,3)*s,"mm"),heights=unit(c(3,12,157,10,3)*s,"mm"))
  if(tag) gt <- gtable_add_grob(gt,textGrob("B",x=0,just="left",
    gp=gpar(fontfamily=FONT,fontsize=24,fontface="bold")),t=2,l=2,r=4)
  gt <- gtable_add_grob(gt,ggplotGrob(map_panel(s)),t=3,b=4,l=2,clip="off")
  gtable_add_grob(gt,right,t=3,l=4,clip="off")
}

paired_figure <- function() {
  label <- function(x) textGrob(x,x=unit(2,"mm"),just="left",gp=gpar(fontfamily=FONT,fontface="bold",fontsize=24))
  layout <- gtable(widths=unit(c(124,3,149),"mm"),heights=unit(c(10,139),"mm"))
  layout <- gtable_add_grob(layout,label("A"),t=1,l=1)
  layout <- gtable_add_grob(layout,label("B"),t=1,l=3)
  layout <- gtable_add_grob(layout,ggplotGrob(heatmap(TRUE)),t=2,l=1)

  s <- .645
  map <- grobTree(cluster_map(s,FALSE,TRUE),
    vp=viewport(y=.54,width=unit(230*s,"mm"),height=unit(185*s,"mm")))
  gtable_add_grob(layout,map,t=2,l=3)
}

save_map(paired_figure(),"Figure_6",276,149)
