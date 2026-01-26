# Chom_assemblies-2023vs2025.R 
# uses alignment_region_dotplot-FUNCTIONS.R tools to produce 
# legible dotplots from standard mummer alignments (seed match 1000 bp)
# between 2 references for Cochliomyia hominivorax:
#  2023 from NC State https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_004302925.2/
#    Tadonnet et al 2023
#  2025 from USDA
# Showing alignments separately for autosomes, X chromosome, and Y chromosome
library(tidyverse)

setwd("C:/Users/david.luecke/Code/Chom_2025_depths/")

# FUNCTIONS
##### 
# function to list dfs of match coordinates and sequence ref/qry lengths ("breaks")
# new version using mummer's coord output format, along with fai index files for seq lengths
#   FAI inputs need sequence ID and length columns, 
#   can use/reuse any version so long as all aligned sequences represented
make.l.coords <- function(COORDSFILE, REF_FAI, QRY_FAI){
  # read coords format, skip first 5 header lines
  df.coords <- read.table(COORDSFILE, stringsAsFactors = F, skip = 5)
  # drop formatting separating columns
  df.coords <- df.coords[,-c(3,6,9,11,14)]
  # rename to work with downstream subsetting/plot functions
  colnames(df.coords) <- c("R1", "R2", "Q1", "Q2", 
                           "ref_length", "qry_length", 
                           "pctID",
                           "ref_SeqName", "qry_SeqName")
  # assign orientation, in coords format reverse matches shown in query start/stop reversal
  df.coords$orientation <- apply(df.coords, 1, FUN = function(x){
    if( x[3] <= x[4] ){return("forward")}
    if( x[3] >= x[4] ){return("reverse")}
  })
  
  # "breaks" dfs for tracking sequence lengths
  df.breaksRef <- read.table(REF_FAI)
  df.breaksRef <- df.breaksRef[,c(1,2)] 
  colnames(df.breaksRef) <- c("SeqName", "SeqLength")
  rownames(df.breaksRef) <- df.breaksRef$SeqName
  
  df.breaksQry <- read.table(QRY_FAI)
  df.breaksQry <- df.breaksQry[,c(1,2)]
  colnames(df.breaksQry) <- c("SeqName", "SeqLength")
  rownames(df.breaksQry) <- df.breaksQry$SeqName
  
  return( list(coords = df.coords, breaksRef = df.breaksRef, breaksQry = df.breaksQry, filename = COORDSFILE) )
}

# Function to build a df with subset of coordinates from given sequence names in order given, by default returns df.coords
Get.ScaffoldCoordsDF <- function(L.COORDS, REFERENCE=NULL, QUERY=NULL, 
                                MIN_REF_LENGTH=0, MIN_QRY_LENGTH=0,
                                MAX_REF_LENGTH=F, MAX_QRY_LENGTH=F,
                                MIN_MATCH_LENGTH=0){
  
  COORDS <- L.COORDS$coords
  BREAKS_REF <- L.COORDS$breaksRef
  BREAKS_QRY <- L.COORDS$breaksQry
  
  # Set default REFERENCE and QUERY based on L.COORDS breaks df 
  if( is.null(REFERENCE) ){
    REFERENCE <- BREAKS_REF$SeqName
  }
  if( is.null(QUERY) ){
    QUERY <- BREAKS_QRY$SeqName
  }
  
  # filter qry and ref by length
  REFERENCE <- REFERENCE[BREAKS_REF[REFERENCE,]$SeqLength > MIN_REF_LENGTH]
  QUERY <- QUERY[BREAKS_QRY[QUERY,]$SeqLength > MIN_QRY_LENGTH]
  # if filtering for MAX length (by default skip)
  if( is.numeric(MAX_REF_LENGTH) ){
    REFERENCE <- REFERENCE[BREAKS_REF[REFERENCE,]$SeqLength < MAX_REF_LENGTH]
  }
  if( is.numeric(MAX_QRY_LENGTH) ){
    QUERY <- QUERY[BREAKS_QRY[QUERY,]$SeqLength < MAX_QRY_LENGTH]
  }
  
  # get matches for qry and reference
  DF.COORDS_SUBSET <- COORDS[ (COORDS$ref_SeqName %in% REFERENCE) & (COORDS$qry_SeqName %in% QUERY) ,]
  
  # filter based on minimum match length
  DF.COORDS_SUBSET <- DF.COORDS_SUBSET[ (abs(DF.COORDS_SUBSET$ref_length) > MIN_MATCH_LENGTH) &
                                          (abs(DF.COORDS_SUBSET$qry_length) > MIN_MATCH_LENGTH),]
  
  REFERENCE <- REFERENCE[ REFERENCE %in% DF.COORDS_SUBSET$ref_SeqName ]
  QUERY <- QUERY[ QUERY %in% DF.COORDS_SUBSET$qry_SeqName ]

  # lengths of remaining qry/scaffs
  LENGTHS_REF <- sapply(REFERENCE, function(x) { as.numeric(BREAKS_REF[x,]$SeqLength) }) 
  LENGTHS_QRY <- sapply(QUERY, function(x) { as.numeric(BREAKS_QRY[x,]$SeqLength) })
  
  STARTPOS_REF <- c(1, 1+cumsum(LENGTHS_REF)[-length(LENGTHS_REF)] )
  names(STARTPOS_REF) <- REFERENCE
  STARTPOS_QRY <- c(1, 1+cumsum(LENGTHS_QRY)[-length(LENGTHS_QRY)] )
  names(STARTPOS_QRY) <- QUERY
  
  DF.COORDS_SUBSET$ref_StartPos <- STARTPOS_REF[DF.COORDS_SUBSET$ref_SeqName]
  DF.COORDS_SUBSET$qry_StartPos <- STARTPOS_QRY[DF.COORDS_SUBSET$qry_SeqName]
  
  DF.COORDS_SUBSET$ref_SeqLength <- LENGTHS_REF[DF.COORDS_SUBSET$ref_SeqName]
  DF.COORDS_SUBSET$qry_SeqLength <- LENGTHS_QRY[DF.COORDS_SUBSET$qry_SeqName]
  
  DF.COORDS_SUBSET[,c('R1','R2')] <- DF.COORDS_SUBSET[,c('R1','R2')] + #- 
    DF.COORDS_SUBSET$ref_StartPos 
  
  DF.COORDS_SUBSET[,c('Q1','Q2')] <- DF.COORDS_SUBSET[,c('Q1','Q2')] + #- 
    DF.COORDS_SUBSET$qry_StartPos
  
  # Add pctID column if doesn't exist (default 100)
  if( ! "pctID" %in% colnames(DF.COORDS_SUBSET) ){
    DF.COORDS_SUBSET$pctID = 100
  }
  
  return(DF.COORDS_SUBSET)
  
}

Plot.DFCoords <- function(L.COORDS, REFERENCE=NULL, QUERY=NULL, REORDER_QRY = F,  # reorder query names by ref position
                         MIN_REF_LENGTH = 0, MIN_QRY_LENGTH = 0, MIN_MATCH_LENGTH = 0, 
                         MAX_REF_LENGTH = F, MAX_QRY_LENGTH = F,
                         TIC_LABELS = FALSE, TIC_COUNT = 40, 
                         COORD_OFFSET = 0.02,
                         LINEWIDTH = 1, ALPHA = 0.25, POINTSIZE = 0.8,
                         SEQLABANGLE = 45,
                         MAR_T = 25, MAR_R = 5, MAR_B = 5, MAR_L = 10,
                         LAB_REF = "", LAB_QRY = ""){
  
  COORDS <- L.COORDS$coords
  BREAKS_REF <- L.COORDS$breaksRef
  BREAKS_QRY <- L.COORDS$breaksQry
  
  # Set default REFERENCE and QUERY based on L.COORDS breaks df 
  if( is.null(REFERENCE) ){
    REFERENCE <- BREAKS_REF$SeqName
  }
  if( is.null(QUERY) ){
    QUERY <- BREAKS_QRY$SeqName
  }
  
  # filter qry and ref by length, make sure is character vector
  REFERENCE <- REFERENCE[BREAKS_REF[REFERENCE,]$SeqLength > MIN_REF_LENGTH] %>% as.character()
  QUERY <- QUERY[BREAKS_QRY[QUERY,]$SeqLength > MIN_QRY_LENGTH] %>% as.character()
  COORDS <- COORDS[((COORDS$ref_SeqName %in% REFERENCE) & (COORDS$qry_SeqName %in% QUERY)),]
  # if filtering for MAX length (by default skip)
  if( is.numeric(MAX_REF_LENGTH) ){
    REFERENCE <- REFERENCE[BREAKS_REF[REFERENCE,]$SeqLength < MAX_REF_LENGTH]
  }
  if( is.numeric(MAX_QRY_LENGTH) ){
    QUERY <- QUERY[BREAKS_QRY[QUERY,]$SeqLength < MAX_QRY_LENGTH]
  }
  
  
  DF_COORDS <- Get.ScaffoldCoordsDF(L.COORDS = L.COORDS, REFERENCE = REFERENCE, QUERY = QUERY, 
                                   MIN_REF_LENGTH = MIN_REF_LENGTH, MIN_QRY_LENGTH = MIN_QRY_LENGTH,
                                   MAX_REF_LENGTH = MAX_REF_LENGTH, MAX_QRY_LENGTH = MAX_QRY_LENGTH,
                                   MIN_MATCH_LENGTH = MIN_MATCH_LENGTH)
  
  if( nrow(DF_COORDS) > 0 ){
    
    REF_STARTPOS <- unique(DF_COORDS$ref_StartPos)
    REF_SEQNAMES <- unique(DF_COORDS$ref_SeqName)
    QRY_STARTPOS <- unique(DF_COORDS$qry_StartPos)
    QRY_SEQNAMES <- unique(DF_COORDS$qry_SeqName)
    REF_MAX = max(DF_COORDS$ref_StartPos + DF_COORDS$ref_SeqLength)
    QRY_MAX = max(DF_COORDS$qry_StartPos + DF_COORDS$qry_SeqLength)
    REF_MIN = 0
    QRY_MIN = 0
    
    # find subset of scaffold positions for axis marking, if requested (doing this with empty scaffolds caused problems, wouldn't need tics for empties anyway)
    if( TIC_COUNT > 0 ){
      REF_TIC_SPACING = as.integer( (REF_MAX-REF_MIN) / TIC_COUNT )
      QRY_TIC_SPACING = as.integer( (QRY_MAX-QRY_MIN) / TIC_COUNT )
      
      GetAxisTics <- function(POSITIONS, SPACING) {
        TICGUIDE <- c( seq( min(POSITIONS), max(POSITIONS), by = SPACING ), max(POSITIONS) )
        TICINDEX <- sapply(TICGUIDE, function(guidepoint) which.min( abs(POSITIONS - guidepoint) ) ) %>% unique()
        TICPOSITIONS <- POSITIONS[TICINDEX][unique( c(1, which( diff(POSITIONS[TICINDEX[-length(TICINDEX)]]) > SPACING ), length(TICINDEX)) )] 
        return(TICPOSITIONS[ diff(TICPOSITIONS) > SPACING ])
      }
      
      l.REF_TIC_POSITIONS <- lapply(REF_SEQNAMES, function(seq){ 
        GetAxisTics( sort(c( DF_COORDS[DF_COORDS$ref_SeqName==seq,]$R1, DF_COORDS[DF_COORDS$ref_SeqName==seq,]$R2 )) , REF_TIC_SPACING)
      })
      names(l.REF_TIC_POSITIONS) <- REF_SEQNAMES
      l.REF_TIC_LABELS <- lapply(REF_SEQNAMES, function(seq){ 
        l.REF_TIC_POSITIONS[[seq]] - DF_COORDS[DF_COORDS$ref_SeqName==seq,]$ref_StartPos[1] + 1
      })
      names(l.REF_TIC_LABELS) <- REF_SEQNAMES
      df.REF_TICS <- data.frame(position = unlist(l.REF_TIC_POSITIONS), label = as.character(unlist(l.REF_TIC_LABELS)))
      
      l.QRY_TIC_POSITIONS <- lapply(QRY_SEQNAMES, function(seq){ 
        GetAxisTics(sort(c(DF_COORDS[DF_COORDS$qry_SeqName==seq,]$Q1, DF_COORDS[DF_COORDS$qry_SeqName==seq,]$Q2)), QRY_TIC_SPACING)
      })
      names(l.QRY_TIC_POSITIONS) <- QRY_SEQNAMES
      l.QRY_TIC_LABELS <- lapply(QRY_SEQNAMES, function(seq){ 
        l.QRY_TIC_POSITIONS[[seq]] - DF_COORDS[DF_COORDS$qry_SeqName==seq,]$qry_StartPos[1] + 1
      })
      names(l.QRY_TIC_LABELS) <- QRY_SEQNAMES
      df.QRY_TICS <- data.frame(position = unlist(l.QRY_TIC_POSITIONS), label = as.character(unlist(l.QRY_TIC_LABELS)))
    } else {
      df.REF_TICS <- data.frame(position = c(REF_MAX), label = c(""))
      df.QRY_TICS <- data.frame(position = c(QRY_MAX), label = c(""))
    }
    
    
    XPOS = "bottom"
    YPOS = "right"
    
    p1 <- ggplot(DF_COORDS, aes(x=R1, y=Q1)) +
      geom_point(aes(color=orientation), alpha=ALPHA, size=POINTSIZE) +
      geom_point(aes(x=R2, y=Q2, color=orientation), alpha=ALPHA, size=POINTSIZE) +
      geom_segment(aes(xend=R2, yend=Q2, color = orientation), linewidth = LINEWIDTH) +
      labs(x=LAB_REF, y=LAB_QRY) + 
      scale_color_manual(values = c("forward" = brewer.pal(3,"Dark2")[1],
                                    "reverse" = brewer.pal(3,"Dark2")[2])) 
    
    
    p2 <- p1 +
      geom_segment(data = data.frame(x = c(REF_STARTPOS, REF_MAX), xend=c(REF_STARTPOS, REF_MAX), y=QRY_MIN, yend=QRY_MAX), 
                   aes(x=x, xend=xend, y=y, yend=yend), color = "slateblue", linetype='solid', linewidth=0.25, inherit.aes = F) + 
      geom_segment(data = data.frame(x=REF_MIN, xend=REF_MAX, y = c(QRY_STARTPOS, QRY_MAX), yend = c(QRY_STARTPOS, QRY_MAX)), 
                   aes(x=x, xend=xend, y=y, yend=yend), color = "slateblue", linetype='solid', linewidth=0.25, inherit.aes = F) +
      scale_x_continuous(breaks = c(REF_STARTPOS, df.REF_TICS$position), 
                         labels = c(REF_SEQNAMES, rep("", nrow(df.REF_TICS))), position = XPOS,
                         minor_breaks = NULL) +
      scale_y_continuous(breaks = c(QRY_STARTPOS, df.QRY_TICS$position),
                         labels = c(QRY_SEQNAMES, rep("", nrow(df.QRY_TICS))), position = YPOS,
                         minor_breaks = NULL ) + 
      guides(color = guide_legend(override.aes = list(linewidth = LINEWIDTH))) + 
      theme_minimal() 
    
    if( TIC_LABELS ){
      
      p2 <- p2 +
        geom_text(data = df.REF_TICS %>% filter(position > REF_MIN, position < REF_MAX), 
                  aes(x = position, y = QRY_MIN-1, label = label), angle = -45, hjust = 0, vjust = 1, size = 2) +
        geom_text(data = df.QRY_TICS %>% filter(position > QRY_MIN, position < QRY_MAX), 
                  aes(x = REF_MAX + 1, y = position, label = label), angle = 45, hjust = 0, vjust = 1, size = 2) +
        coord_cartesian(xlim = c( (REF_MIN + COORD_OFFSET*(REF_MAX-REF_MIN)), 
                                  (REF_MAX + COORD_OFFSET*(REF_MAX-REF_MIN)) ), 
                        ylim = c( (QRY_MIN - COORD_OFFSET*(QRY_MAX-QRY_MIN)), 
                                  (QRY_MAX + COORD_OFFSET*(QRY_MAX-QRY_MIN)) )) 
      
    } else {
      
      p2 <- p2 +
        coord_cartesian(xlim = c( (REF_MIN + COORD_OFFSET*(REF_MAX-REF_MIN)), 
                                  (REF_MAX - COORD_OFFSET*(REF_MAX-REF_MIN)) ), 
                        ylim = c( (QRY_MIN + COORD_OFFSET*(QRY_MAX-QRY_MIN)), 
                                  (QRY_MAX - COORD_OFFSET*(QRY_MAX-QRY_MIN)) )) 
      
      
    }
    
    return(p2 +
             theme(plot.margin = margin(MAR_T, MAR_R, MAR_B, MAR_L), 
                   axis.title.y.right = element_text(angle = 90),
                   axis.text.x = element_text(angle = -SEQLABANGLE, 
                                              hjust = 0, vjust = 0, 
                                              color = "slateblue", 
                                              face = "bold"), 
                   axis.text.y = element_text(angle = 90-SEQLABANGLE, 
                                              hjust = 0, vjust = 0, 
                                              color = "slateblue", 
                                              face = "bold") )
           
    )
  } else {
    return(NULL)
  }
}


#####

# coord lists by species (all against Chom ref except Cmac hap2)
# Chom 
# reference (includes X and Y)
l.coords_ChomRef_Chom22 <- make.l.coords("Chom_reference-vs-Chom_2023-c1000.coords",
                                         "Chom_reference.fasta.fai", 
                                         "Chom_2023.fasta.fai")
# hap2 (includes X, which was removed for NCBI submission)
l.coords_ChomH2_Chom22 <- make.l.coords("Chom_hap2-vs-Chom_2023-c1000.coords",
                                        "Chom_hap2.fasta.fai",
                                        "Chom_2023.fasta.fai")

# Autosome plot, only scaffolds >10Mb
# Reference
p.ChomRefs_autosomes <- Plot.DFCoords(l.coords_ChomRef_Chom22, 
                         LAB_REF = "Chom reference 2025",
                         LAB_QRY = "Chom reference 2023",
                         MIN_REF_LENGTH = 10000000,
                         MIN_QRY_LENGTH = 10000000,
                         MIN_MATCH_LENGTH = 5000,
                         TIC_COUNT = 0,
                         SEQLABANGLE = 0)
# Hap2
p.ChomH2_autosomes <- Plot.DFCoords(l.coords_ChomH2_Chom22, 
                                     LAB_REF = "Chom hap2 2025",
                                     LAB_QRY = "Chom reference 2023",
                                     MIN_REF_LENGTH = 10000000,
                                     MIN_QRY_LENGTH = 10000000,
                                     MIN_MATCH_LENGTH = 5000,
                                     TIC_COUNT = 0,
                                     SEQLABANGLE = 0)


# X chromosome plot, 2025 X against 2023 non-autosome scaffolds >50kb
# Reference
p.ChomRefs_X <- Plot.DFCoords(l.coords_ChomRef_Chom22,
                             REFERENCE = c('ChromosomeX'),
                             QUERY = (l.coords_ChomRef_Chom22$breaksQry %>% 
                                        filter(SeqLength < 10000000) %>%
                                        arrange(desc(SeqLength)))$SeqName ,
                             LAB_REF = "Chom reference 2025",
                             LAB_QRY = "Chom reference 2023",
                             MIN_QRY_LENGTH = 50000,
                             TIC_LABELS = T,
                             SEQLABANGLE = 0)
# Hap2 (should be identical)
p.ChomH2_X <- Plot.DFCoords(l.coords_ChomH2_Chom22,
                             REFERENCE = c('ChromosomeX'),
                             QUERY = (l.coords_ChomRef_Chom22$breaksQry %>% 
                                        filter(SeqLength < 10000000) %>%
                                        arrange(desc(SeqLength)))$SeqName ,
                             LAB_REF = "Chom hap2 2025",
                             LAB_QRY = "Chom reference 2023",
                             MIN_QRY_LENGTH = 50000,
                             TIC_LABELS = T,
                             SEQLABANGLE = 0)


# Y chromosome plot, 2025 Y against all 2023 non-autosome scaffolds
p.ChomRefs_Y <- Plot.DFCoords(l.coords_ChomRef_Chom22,
                             REFERENCE = c('ChromosomeY'),
                             QUERY = (l.coords_ChomRef_Chom22$breaksQry %>% 
                                        filter(SeqLength < 10000000) %>%
                                        arrange(desc(SeqLength)))$SeqName ,
                             LAB_REF = "Chom reference 2025",
                             LAB_QRY = "Chom reference 2023",
                             TIC_LABELS = T,
                             SEQLABANGLE = 45)

pdf(file = "Chom_alignments-2023vs2025.pdf")
p.ChomRefs_autosomes
p.ChomH2_autosomes
p.ChomRefs_X
p.ChomRefs_Y
dev.off()
