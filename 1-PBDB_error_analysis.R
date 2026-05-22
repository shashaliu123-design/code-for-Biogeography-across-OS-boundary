#######################################################################################################

# AUTOMATED TAXONOMIC AND STRATIGRAPHIC ERRROR CLEANING OF THE PALAEOBIOLOGY DATABASE

#######################################################################################################



# SETUP ###############################################################################################
#
# This script builds the necessary subdirectories from itself as needed and installs all necessary    #
# packages for running, including installation of the custom cleaning library from GitHub             #

# reset environment
rm(list = ls())
# get the location of this script and the script name
wd <- dirname(rstudioapi::getSourceEditorContext()$path)
sp <- rstudioapi::getSourceEditorContext()$path
# set the working directory to the script location
setwd(wd)
# script options
redownload = FALSE

# build the directory structure from this location if it has not been done previously
if(!file.exists(paste0(wd, "/Data"))) {dir.create(file.path(paste0(wd, "/Data")))}
if(!file.exists(paste0(wd, "/RData"))) {dir.create(file.path(paste0(wd, "/RData")))}
if(!file.exists(paste0(wd, "/Plots"))) {dir.create(file.path(paste0(wd, "/Plots")))}

# list of required packages on CRAN
list_of_packages <- c("stringr", "chronosphere", "data.table", "segmented", "scales")
new_packages <- list_of_packages[!(list_of_packages %in% installed.packages()[,"Package"])]
# install packages if not present
if (length(new_packages)) install.packages(new_packages, repos = "https://www.stats.bris.ac.uk/R/")
# install custom package
if(!"fossilbrush" %in% installed.packages()[,"Package"]) {devtools::install_github("jf15558/fossilbrush")}

# load packages
library(stringr) # CRAN
library(chronosphere) # CRAN
library(data.table) # CRAN
library(fossilbrush) # Github
library(segmented)
library(scales)
library(divDyn)

# clean environment
rm("list_of_packages", "new_packages", "sp", "wd")



# DOWNLOAD DATA #######################################################################################
#
# Occurrence data is downloaded using the get_pbdb custom function, updating chronostratigraphy       #
# to the GTS 2020 standard and adding a kingdom column into the taxonomy. The download is peformed    #
# if data is not present in /Data, or if redownload = TRUE

# download occurrence data if not present in the directory or if redownload is requested
if(length(list.files("Data/", pattern = "PBDB")) == 0 | redownload) {
  
  # remove previous files if present
  unlink(list.files("Data/", pattern = "PBDB", full.names = TRUE))
  # set download location and perform
  dpath <- paste0("Data/PBDB_4500-0Ma_",
                  str_replace_all(str_replace_all(Sys.time(), fixed(":"), "-"), fixed(" "), "-"))
  pbdb <- get_pbdb(interval = c(4500, 0), tscale = "GTS2020", fname = dpath)
  rm("dpath")
}



# CHECK PBDB TAXONOMY FOR IMPUTATION ERRORS AND INCONSISTENCIES #######################################
#
# Here we iteratively apply our clean_taxonomy function to iteratively identify data issues. A fully  #
# cleaned dataset can be extracted from output$data, but it is advisable to scan the reported issues  #
# to be safe. As such, the manual cleaning on the basis of the flags is given below                   #

# check for objects
if(!all(c("pbdb") %in% ls())) {
  fl <- list.files("Data/", pattern = "PBDB", full.names = TRUE)
  pbdb <- fread(fl, data.table = FALSE)
  pbdb[pbdb == ""] <- NA
  rm(fl)
}

# cut to columns of interest
pbdb <- pbdb[,c( "phylum", "class", "order", "family", "genus",
                 "max_ma", "min_ma", "collection_no","early_interval",
                 "occurrence_no","record_type","reid_no","flags","accepted_name",
                 "accepted_attr","accepted_rank","accepted_no","late_interval",
                 "ref_author","ref_pubyr","reference_no",
                 "plant_organ","plant_organ2","abund_value","abund_unit","taxon_environment",
                 "environment_basis","motility","motility_basis","life_habit","life_habit_basis",
                 "vision","vision_basis","diet","diet_basis","reproduction",
                 "reproduction_basis","ontogeny","ontogeny_basis","ecospace_comments",
                 "composition","architecture","thickness","reinforcement",
                 "taphonomy_basis","collection_name","collection_subset","collection_aka",
                 "lng","lat","cc","state","county","latlng_basis","latlng_precision",
                 "geogscale","geogcomments","paleomodel","paleolng","paleolat","geoplate",
                 "protected","formation","stratgroup","member",
                 "stratscale","zone","localsection","localbed","localorder","regionalsection",
                 "regionalbed","regionalorder","stratcomments","lithdescript","lithology1",
                 "lithadj1","lithification1","minor_lithology1","fossilsfrom1","lithology2",
                 "lithadj2","lithification2","minor_lithology2","fossilsfrom2",
                 "environment","tectonic_setting","geology_comments","time_bins","time_contain",
                 "time_major","time_buffer","time_overlap","collection_type","collection_methods",
                 "museum","collection_coverage","collection_size","rock_censused","collectors",
                 "collection_dates","collection_comments","taxonomy_comments","research_group",
                 "primary_reference")]

# set up objects for cleaning protocol
p_ranks = c( "phylum", "class", "order", "family", "genus")
p_pref = list( NULL, NULL, NULL, NULL,
              c("Pro", "Proto", "Eo", "Eu", "Pseud", "Micro", "Macro", "Neo", "Plesio"))
p_suff = list( NULL, NULL, NULL, NULL,
              c("iella", "ella", "ina", "aria", "ites", "oides", "ulus", "etta"))
p_exclude = list("NO_PHYLUM_SPECIFIED", "NO_CLASS_SPECIFIED",
                 "NO_ORDER_SPECIFIED", "NO_FAMILY_SPECIFIED", "NO_GENUS_SPECIFIED")

# scan for errors and ave
scan_one <- check_taxonomy(pbdb, ranks = p_ranks, pref_set = p_pref, suff_set = p_suff,
                           exclude_set = p_exclude, resolve_duplicates = FALSE)
saveRDS(scan_one, "RData/scan_one.RData")

# The function identified multiple error types. So that potential issues during cleaning are not      #
# propagated into classification resolution, they are resolved semi-manually below, using a mixture   #
# of the cleaning outputs and user decisions                                                          #

# clear unspecified taxonomic levels and polyphyletic clades to NA
for(i in 1:5) {
  pbdb[which(pbdb[,p_ranks[i]] %in% c("Uncertain", "Problematica", "Problematikum", "Petalonamae",
                                      "Thallophyta", paste0("NO_", toupper(p_ranks[i]), "_SPECIFIED"))),
       p_ranks[i]] <- NA
}

# elevate subgenera to genera to clean non-letter chars
br <- word(grep("(\\(+.+\\))", pbdb$genus, value = TRUE), 2)
br <- gsub("\\(|\\)", "", br)
pbdb$genus[grep("(\\(+.+\\))", pbdb$genus)] <- br

# clear chosen synonyms
pbdb$class[which(pbdb$class == "Pteraspidomorphi")] <- "Pteraspidomorpha"
pbdb$class[which(pbdb$class == "Actinopteri")] <- "Actinopterygii"
keep_ord <- readRDS("RData/keep_ord.RData")
err_ord <- scan_one$synonyms[which(scan_one$synonyms$level == "order"),]
for(i in 1:nrow(err_ord)) {
  if(paste(err_ord$t1[i], err_ord$t2[i], sep = "|") %in% keep_ord) {
    pbdb$order[which(pbdb$order ==
                     c(err_ord$t1[i],err_ord$t2[i])[which.min(c(err_ord$freq1[i], err_ord$freq2[i]))])] <-
                     c(err_ord$t1[i], err_ord$t2[i])[which.max(c(err_ord$freq1[i], err_ord$freq2[i]))]
  }
}
err_fam <- scan_one$synonyms[which(scan_one$synonyms$level == "family"),]
keep_fam <- readRDS("RData/keep_fam.RData")
for(i in 1:nrow(err_fam)) {
  if(paste(err_fam$t1[i], err_fam$t2[i], sep = "|") %in% keep_fam) {
    pbdb$family[which(pbdb$family ==
                      c(err_fam$t1[i], err_fam$t2[i])[which.min(c(err_fam$freq1[i], err_fam$freq2[i]))])] <-
                      c(err_fam$t1[i], err_fam$t2[i])[which.max(c(err_fam$freq1[i], err_fam$freq2[i]))]
  }
}
err_gen <- scan_one$synonyms[which(scan_one$synonyms$level == "genus"),]
for(i in 1:nrow(err_gen)) {
  if(err_gen$m2[i] < 0.2) {
    pbdb$genus[which(pbdb$genus ==
                     c(err_gen$t1[i], err_gen$t2[i])[which.min(c(err_gen$freq1[i], err_gen$freq2[i]))])] <-
                     c(err_gen$t1[i], err_gen$t2[i])[which.max(c(err_gen$freq1[i], err_gen$freq2[i]))]
  }
}
# clear cases where names have been inappropriately reused at different levels
pbdb$class[which(pbdb$phylum == "Rhizopodea")] <- "Rhizopodea"
pbdb$phylum[which(pbdb$class == "Rhizopodea")] <- pbdb$phylum[which(pbdb$class == "Rhizopodea")][1]
pbdb$family[which(pbdb$family == "Murina")] <- "Muridae"

# plot of exemplar graph topologies (to be done with the original PBDB download, not output of scan_two)
cairo_pdf("Plots/Fig_S1_Hierarchies.pdf", height = 8, width = 7)
par(mfrow = c(3, 2))
par(mar = c(0, 0, 0, 0))
plot_taxa(x = pbdb, taxon = c("Phacops", "Coelophysis"), trank = c("genus", "genus"),
          ranks = p_ranks, mode = "parent")
text(-1, 1.3, "A", cex = 2)
plot_taxa(x = pbdb, taxon = "Meiolaniidae", trank = "family", ranks = p_ranks, mode = "parent")
text(-1, 1.3, "B", cex = 2)
plot_taxa(x = pbdb, taxon = "Megalosauridae", trank = "family", ranks = p_ranks, mode = "parent")
text(-1, 1.3, "C", cex = 2)
plot_taxa(x = pbdb, taxon = "Rigbyella", trank = "genus", ranks = p_ranks, mode = "parent")
text(-1, 1.3, "D", cex = 2)
plot_taxa(x = pbdb, taxon = "Mesophyllum", trank = "genus", ranks = p_ranks, mode = "parent")
text(-1, 1.3, "E", cex = 2)
plot_taxa(x = pbdb, taxon = "Acanthodiscus", trank = "genus", ranks = p_ranks, mode = "parent")
text(-1, 1.3, "F", cex = 2)
dev.off()

# we now rerun the cleaning routine, this time without the time-intensive synonym checking and with   #
# the duplicate classification resolution procedure, taking the output as the cleaned dataset         #

# rerun cleaning routine with classification resolution, skipping synonym checks
scan_two <- check_taxonomy(pbdb, ranks = p_ranks,
                           routine = c("format_check", "discrete_ranks", "find_duplicates"),
                           resolve_duplicates = TRUE, clean_name = FALSE)
pbdb <- scan_two$data
saveRDS(scan_two, "RData/scan_two.RData")

# final scan to confirm no classification errors
scan_three <- check_taxonomy(pbdb, ranks = p_ranks,
                             routine = c("format_check", "discrete_ranks", "find_duplicates"),
                             clean_name = FALSE)
saveRDS(scan_three, "RData/scan_three.RData")

# we also need to error check the pbdb ages in case any FADs are younger than their corresponding     #
# LADs. This can be done logically, but the functionality is inbuilt as an error message in the       #
# age_ranges function, so it is used below for convenience                                            #

# check occurrence ages
age_ranges(pbdb)
age2 <- which(pbdb$min_ma > pbdb$max_ma)
fad2 <- pbdb$min_ma[which(pbdb$min_ma > pbdb$max_ma)]
lad2 <- pbdb$max_ma[which(pbdb$min_ma > pbdb$max_ma)]
pbdb$max_ma[age2] <- fad2
pbdb$min_ma[age2] <- lad2
pbdb_ranges <- age_ranges(pbdb)
saveRDS(pbdb, "RData/save0.RData")
saveRDS(pbdb_ranges, "RData/pbdb_ranges.RData")

# clean environment
rm(p_exclude, p_pref, p_suff, scan_one, scan_two, age2, fad2, lad2,
   err_fam, err_gen, err_ord, br, keep_fam, keep_ord)


# REFORMAT SEPKOSKI FROM CHRONOSPHERE #################################################################
#
# Here, a few inconsistencies in the copy of the Sepkoski Compendium hosted on chronosphere are       #
# corrected, then numeric ages from GTS 2020 assigned based on the interval abbreviations given in    #
# original compendium documentation                                                                   #
#
# get database
sepkoski <- fetch("sepkoski")

# The misabbreviation of Maastrichtian is updated
sepkoski$BASE_STG <- gsub("Maes", "Maas", sepkoski$BASE_STG)
sepkoski$TOP_STG <- gsub("Maes", "Maas", sepkoski$TOP_STG)
# question marks are removed
sepkoski$BASE_STG <- gsub("\\?", "", sepkoski$BASE_STG)
sepkoski$TOP_STG <- gsub("\\?", "", sepkoski$TOP_STG)
sepkoski$BASE_S <- gsub("\\?", "", sepkoski$BASE_S)
sepkoski$TOP_S <- gsub("\\?", "", sepkoski$TOP_S)
# trailing whitespace is removed
sepkoski$BASE_STG <- gsub(" ", "", sepkoski$BASE_STG)
sepkoski$TOP_STG <- gsub(" ", "", sepkoski$TOP_STG)

# lower, middle and upper are combined explicitly with the period name
sepkoski$BASE_STG[grep("^[lmu]$", sepkoski$BASE_STG)] <-
  paste0(sepkoski$BASE_S[grep("^[lmu]$", sepkoski$BASE_STG)],
         "(", grep("^[lmu]$", sepkoski$BASE_STG, value = TRUE), ")")
sepkoski$TOP_STG[grep("^[lmu]$", sepkoski$TOP_STG)] <-
  paste0(sepkoski$TOP_S[grep("^[lmu]$", sepkoski$TOP_STG)],
         "(", grep("^[lmu]$", sepkoski$TOP_STG, value = TRUE), ")")

# convert the Recent specifier to the explicit name
sepkoski$TOP_STG[grep("\\*", sepkoski$TOP_STG)] <- "R"
# in a very small number of cases, no stage is given, so the period assignment is taken instead
sepkoski$BASE_STG[which(sepkoski$BASE_STG == "")] <- sepkoski$BASE_S[which(sepkoski$BASE_STG == "")]

# single stage taxa have the stage repeated for their top stage
sepkoski$TOP_STG[which(nchar(sepkoski$TOP_STG) == 0)] <-
  sepkoski$BASE_STG[which(nchar(sepkoski$TOP_STG) == 0)]

# subset sepkoski to occurrences without 999 ages (the ones that are valid for analysis)
sepkoski <- sepkoski[which(sepkoski$RANGE_BASE < 999 & sepkoski$RANGE_TOP < 999),]
# reassign numeric ages
data("sep_code")
sepkoski$RANGE_BASE <- sep_code$FAD[match(sepkoski$BASE_STG, sep_code$sepkoski_code)]
sepkoski$RANGE_TOP <- sep_code$LAD[match(sepkoski$TOP_STG, sep_code$sepkoski_code)]
saveRDS(sepkoski, "RData/sepkoski_orig.RData")


# FAD LAD FIGURE PLOT #################################################################################
#
# FAD LAD figure plot to explain error codes                                                          #
#
# plot
cairo_pdf("Plots/Fig_1_Codes.pdf")
plot(NA, NA, type = "n", yaxt = "n", xaxt = "n", xlim = c(0, 1), ylim = c(0, 1), xlab = "", ylab = "")
polygon(x = c(0.3, 0.3, 0.7, 0.7), y = c(0, 0.9, 0.9, 0), col = "grey95", border = NA)
segments(0.3, 0, 0.3, 0.9, lty = 2)
segments(0.7, 0, 0.7, 0.9, lty = 2)
segments(0.1, 0.7, 0.2, 0.7, col = 2)
segments(0.15, 0.6, 0.4, 0.6, col = 2)
segments(0.65, 0.5, 0.9, 0.5, col = 2)
segments(0.7, 0.4, 0.8, 0.4, col = 2)
segments(0.45, 0.3, 0.65, 0.3)
text(0.05, 0.7, "00R")
text(0.1, 0.6, "0R1")
text(0.95, 0.5, "1R0")
text(0.85, 0.4, "R00")
text(0.4, 0.3, "1R1")
text(0.3, 0.95, "Reference FAD")
text(0.7, 0.95, "Reference LAD")
dev.off()


# CHECK SEPKOSKI TAXONOMY FOR IMPUTATION ERRORS AND INCONSISTENCIES ###################################
#
# The Sepkoski Compendium is now scanned for formatting errors in the same way as for the PBDB        #
# although synonyms are not updated to avoid changing the genus-level taxonomy of the database. The   #
# higher taxonomy is then updated to that in the PBDB to allow class-wise tallies later on            #
#
# read in data
sepkoski <- readRDS("RData/sepkoski_orig.RData")
s_ranks <- c("PHYLUM", "CLASS", "ORDER", "GENUS")

# first round of checking
scan_one_s <- check_taxonomy(sepkoski, ranks = s_ranks,resolve_duplicates = TRUE,
                             term_set = c("Sed", "Uncertain", "Problematica", "Others", "Incertae sedis"))
sepkoski <- scan_one_s$data

# resolve rank issues in the Sepkoski compendium - one order name accidentally appears at the genus
# level and is removed, while the brachiopod class Inarticulata re-occurs at the order level
sepkoski$GENUS[which(sepkoski$GENUS == "Gonorhynchiformes")] <- NA
sepkoski$CLASS[which(sepkoski$ORDER == "Inarticulata")] <- "Inarticulata"
sepkoski$ORDER[which(sepkoski$ORDER == "Inarticulata")] <- NA
# annoyingly, higher taxa are used in adjacent gaps at a lower taxonomic level. This would throw off
# hierarchical discretion and so they are overwritten
for(i in 1:nrow(sepkoski)) {
  for(j in 1:2) {
    dup <- which(sepkoski[i,(j + 1):4] == sepkoski[i,j])
    if(length(dup) != 0) {
      sepkoski[i,(dup + j)] <- NA
    }
  }
  if(i != 1) {cat(paste0("\r"))}
  cat(paste0("Rep ", i, "/", nrow(sepkoski), " done"))
}
# remove errant specific epithets present in the genus column
sepkoski$GENUS <- word(sepkoski$GENUS, 1)

# recheck and resolve duplicate classifications
scan_two_s <- check_taxonomy(sepkoski, ranks = s_ranks,
                             routine = c("format_check", "discrete_ranks", "find_duplicates"),
                             resolve_duplicates = TRUE)
sepkoski <- scan_two_s$data

# there are a few cases where the LAD is older than the FAD - presumably this is an
# imputation error and so these erroneous cases are inverted to give correct age ranges
age_ranges(sepkoski, taxonomy = "GENUS", srt = "RANGE_BASE", end = "RANGE_TOP", mode = "max")
age <- which(sepkoski$RANGE_TOP > sepkoski$RANGE_BASE)
fad <- sepkoski$RANGE_TOP[which(sepkoski$RANGE_TOP > sepkoski$RANGE_BASE)]
lad <- sepkoski$RANGE_BASE[which(sepkoski$RANGE_TOP > sepkoski$RANGE_BASE)]
sepkoski$RANGE_BASE[age] <- fad
sepkoski$RANGE_TOP[age] <- lad

# finally align PBDB and Sepkoski classifications
sepkoski <- sepkoski[,c("PHYLUM", "CLASS", "ORDER", "GENUS", "RANGE_BASE", "RANGE_TOP")]
sepkoski$dat <- 1
pbdb_sub <- pbdb[which(pbdb$genus %in% sepkoski$GENUS),
                 c("phylum", "class", "order", "genus", "max_ma", "min_ma")]
pbdb_sub$dat <- 0
colnames(pbdb_sub) <- c("PHYLUM", "CLASS", "ORDER", "GENUS", "RANGE_BASE", "RANGE_TOP", "dat")
comb <- rbind.data.frame(sepkoski, pbdb_sub)
comb2 <- check_taxonomy(comb, routine = "find_duplicates",
                        ranks = c("PHYLUM", "CLASS", "ORDER", "GENUS"), resolve_duplicates = TRUE)
sepkoski2 <- comb2$data
sepkoski2 <- sepkoski2[which(sepkoski2$dat == 1),]

# subset to columns of interest
sepkoski2 <- sepkoski2[,c("PHYLUM", "CLASS", "ORDER", "GENUS", "RANGE_BASE", "RANGE_TOP")]
saveRDS(sepkoski, "RData/sepkoski.RData")
saveRDS(sepkoski2, "RData/sepkoski2.RData")

# clean
rm(scan_one_s, scan_two_s, age, fad, lad, dup, pbdb_sub, comb, comb2)



# CHECK PBDB AGAINST SEPKOSKI #########################################################################
#
# Here, PBDB genera are flagged against the Sepkoski Compendium, collection ages resolved using       #
# consensus calibrations of their Sepkoski taxa, then genera re-flagged                               #
#
# check for objects
if(!all(c("pbdb", "sepkoski") %in% ls())) {
  pbdb <- readRDS("RData/save0.RData")
  sepkoski <- readRDS("RData/sepkoski.RData")
}
s_ranges <- age_ranges(sepkoski, taxonomy = "GENUS", srt = "RANGE_BASE", end = "RANGE_TOP")
colnames(s_ranges) <- c("genus", "max_ma", "min_ma", "rank")

# do range comparison
range_comp_pre <- flag_ranges(x = pbdb, y = s_ranges, xcols <- c("genus", "max_ma", "min_ma"))
pbdb$age_flag_pre <- range_comp_pre$occurrence$status

# resolve
coll_corr <- revise_ranges(x = pbdb, y = s_ranges, err = "age_flag_pre")
pbdb$FAD2 <- coll_corr$occurrence$FAD
pbdb$LAD2 <- coll_corr$occurrence$LAD
pbdb$tax_flag <- coll_corr$occurrence$tax_flag

# recompare and flag
range_comp_post <- flag_ranges(x = pbdb, y = s_ranges, xcols = c("genus", "FAD2", "LAD2"),
                               ycols = c("genus", "max_ma", "min_ma"))
pbdb$age_flag_post <- range_comp_post$occurrence$status

# make plot of consensus distribution
table(coll_corr$collection$status) / nrow(coll_corr$collection)
foo3 <- coll_corr$collection[!coll_corr$collection$revision == "Unchecked",]
cairo_pdf("Plots/Fig_S4_Proportions.pdf", width = 7, height = 7)
par(mar = c(5, 5, 1, 1))
hist(foo3$prop, main = "", xlab = "Collection consensus proportion", ylab = "Frequency")
dev.off()
table(foo3$status) / sum(table(foo3$status))

#save objects
saveRDS(pbdb, "RData/save1.RData")
saveRDS(range_comp_pre, "RData/range_comp_pre.RData")
saveRDS(range_comp_post, "RData/range_comp_post.RData")
saveRDS(coll_corr, "RData/coll_corr.RData")



# SEPKOSKI ERROR PLOTTING #############################################################################
#
# Major piece of figure plotting requiring its own section as it is quite large, and cross plotting   #
#
# load object
if(!all(c("pbdb", "sepkoski") %in% ls())) {
  pbdb <- readRDS("RData/save2.RData")
  range_comp_pre <- readRDS("RData/range_comp_pre.RData")
  range_comp_post <- readRDS("RData/range_comp_post.RData")
  coll_corr <- readRDS("RData/coll_corr.RData")
}
data("GTS2020")

# Fig 1. Sepkoski tallies
cairo_pdf("Plots/Fig_5_Sepkoski.pdf", width = 8, height = 10)
layout(matrix(c(1:4), ncol = 2, byrow = TRUE))
par(mar = c(3, 4, 2, 0.4))
barplot(rbind(table(range_comp_pre$taxon$status),
              table(range_comp_post$taxon$status))[,1:5], beside = TRUE,
        col = c("grey70", "red"), ylim = c(0, 2000), ylab = "Frequency")
text(1.5, 1900, "A", cex = 2)
mtext(side = 1, line = 3, "Error type", cex = 0.8)
par(mar = c(3, 0.4, 2, 4))
barplot(rbind(table(range_comp_pre$occurrence$status),
              table(range_comp_post$occurrence$status))[,2:6], beside = TRUE,
        col = c("grey70", "red"), ylim = c(0, 30000), axes = FALSE)
text(14.5, 29000, "C", cex = 2)
mtext(side = 1, line = 3, "Error type", cex = 0.8)
mtext(side = 4, line = 3, "Frequency", cex = 0.8)
axis(4)

par(mar = c(5, 4, 2, 0.4))
hist(x = c(-range_comp_pre$taxon$fad_diff, range_comp_pre$taxon$lad_diff),
     breaks = seq(from = -600, to = 600), xlim = c(-150, 150), ylim = c(0, 500),
     border = NA, col = "grey70", main = "", xlab = "")
par(new = TRUE)
hist(x = c(-range_comp_post$taxon$fad_diff, range_comp_post$taxon$lad_diff),
     breaks = seq(from = -600, to = 600), xlim = c(-150, 150), border = NA,
     ylim = c(0, 300), col = "red", axes = FALSE, ylab = "", xlab = "", main = "")
par(new = TRUE)
hist(x = c(-range_comp_pre$taxon$fad_diff, range_comp_pre$taxon$lad_diff),
     breaks = seq(from = -600, to = 600), xlim = c(-150, 150), ylim = c(0, 500),
     border = NA, col = alpha("grey70", 0.6), main = "", xlab = "", axes = FALSE)
text(-140, 500, "B", cex = 2)
mtext(side = 1, line = 3, "<- FAD | Range error (Ma) | LAD ->", cex = 0.8)

par(mar = c(5, 0.4, 2, 4))
hist(x = c(-range_comp_pre$occurrence$fad_diff, range_comp_pre$occurrence$lad_diff),
     breaks = seq(from = -600, to = 600), xlim = c(-150, 150), ylim = c(0, 6000),
     border = NA, col = "grey70", main = "", xlab = "", yaxt = "n")
par(new = TRUE)
hist(x = c(-range_comp_post$occurrence$fad_diff, range_comp_post$occurrence$lad_diff),
     breaks = seq(from = -600, to = 600), xlim = c(-150, 150), border = NA,
     ylim = c(0, 2000), col = "red", axes = FALSE, ylab = "", xlab = "", main = "")
par(new = TRUE)
hist(x = c(-range_comp_pre$occurrence$fad_diff, range_comp_pre$occurrence$lad_diff),
     breaks = seq(from = -600, to = 600), xlim = c(-150, 150), ylim = c(0, 6000),
     border = NA, col = alpha("grey70", 0.6), main = "", xlab = "", axes = FALSE)
text(140, 6000, "D", cex = 2)
mtext(side = 1, line = 3, "<- FAD | Range error (Ma) | LAD ->", cex = 0.8)
mtext(side = 4, line = 3, "Frequency", cex = 0.8)
axis(4)
legend(x = 50, y = 4000, col = c("grey70", "red"), bty = "n", pch = 15,
       legend = c("Pre solve", "Post solve"), cex = 0.7)
dev.off()

# match age discrepancy by collection
colls <- unique(pbdb[,c("collection_no", "max_ma", "min_ma", "FAD2", "LAD2")])
colls$revision <- coll_corr[[1]]$revision[match(colls$collection_no, coll_corr[[1]]$assemblage)]
colls <- colls[colls$revision == "Revised",]
# age difference before revision
colls$range1 <- colls$max_ma - colls$min_ma
# age difference after revision
colls$range2 <- colls$FAD2 - colls$LAD2
# decrease in FAD after revision (difference between old and new FAD)
colls$diff1 <- colls$FAD2 - colls$max_ma
# increase in LAD after revision (difference between old and new LAD)
colls$diff2 <- colls$LAD2 - colls$min_ma
colls <- data.table(colls)

# bin collection data and discrepancies
bins <- unique(c(GTS2020$FAD[which(GTS2020$Type == "ICS Age")]), 0)
bins_mpt <- bins[-length(bins)] + diff(bins)
test <- list()
for(i in 1:(length(bins) - 1)) {
  occs2 <- colls[which((colls$max_ma > bins[i + 1] & colls$min_ma <= bins[i + 1]) |
                         (colls$max_ma <= bins[i] & colls$min_ma > bins[i + 1]) |
                         (colls$max_ma <= bins[i] & colls$min_ma > bins[i + 1])),]
  test[[i]] <- as.data.frame(occs2)
}

# collection age range through time, binwise
rng1 <- do.call(rbind, lapply(test, function(x) {summary(x$range1)[c(2, 3, 5)]}))
rng2 <- do.call(rbind, lapply(test, function(x) {summary(x$range2)[c(2, 3, 5)]}))
# average mean collection age range through time
diff1 <- do.call(rbind, lapply(test, function(x) {summary(x$diff1)[c(2, 3, 5)]}))
diff2 <- do.call(rbind, lapply(test, function(x) {summary(x$diff2)[c(2, 3, 5)]}))

# collection age restructuring
# get data
crossf <- unique(pbdb[,c("collection_no", "max_ma", "FAD2")])
crossf <- crossf[-which(crossf$max_ma == crossf$FAD2),]
crossf$bin <- cut(abs(crossf$max_ma - crossf$FAD2), breaks = seq(from = 0, to = 600), labels = FALSE)
crossl <- unique(pbdb[,c("collection_no", "min_ma", "LAD2")])
crossl <- crossl[-which(crossl$min_ma == crossl$LAD2),]
crossl$bin <- cut(abs(crossl$min_ma - crossl$LAD2), breaks = seq(from = 0, to = 600), labels = FALSE)
point.density <- function(x) {
  map <- grDevices:::.smoothScatterCalcDensity(x[,1:2], nbin = 128)
  mkBreaks <- function(u) u - diff(range(u))/(length(u) - 1)/2
  xbin <- cut(x[,1], mkBreaks(map$x1), labels = FALSE)
  ybin <- cut(x[,2], mkBreaks(map$x2), labels = FALSE)
  dens <- map$fhat[cbind(xbin, ybin)]
  dens <- dens / max(dens)
  dens[dens < 0.1] <- 0.1
  dens[is.na(dens)] <- 0
  return(dens)
}
cf_alpha <- point.density(crossf[,2:3])
cl_alpha <- point.density(crossl[,2:3])
cols <-  colorRampPalette(c("blue", "purple", "orange", "red"))(max(c(crossf$bin, crossl$bin)))
crossf$col <- scales::alpha(cols[crossf$bin], alpha = cf_alpha)
crossl$col <- scales::alpha(cols[crossl$bin], alpha = cl_alpha)

# how does precision improve
cairo_pdf("Plots/Fig_6_Time.pdf", width = 10, height = 8)
#par(mfrow = c(1, 2))
par(mar = c(5, 5, 1, 1))
# plot collection age range through time, before and after
plot(bins_mpt[10:26], rng1[,2][10:26], xlim = c(490, 410), ylim = c(0, 50), type = "n",
     ylab = "Collection age uncertainty (Ma)", xlab = "Time (Ma)", col = "red")
epochs <- c(GTS2020$FAD[which(GTS2020$Type == "ICS Epoch")], 0)
cols <- rep(c("grey98", "grey96"), 100)
lapply(1:(length(epochs) - 1), function(x) {
  rect(epochs[x], 0, epochs[x + 1], 50, border = cols[x], col = cols[x])
})

polygon(c(bins_mpt[10:26], rev(bins_mpt[10:26])), c(rng1[,1][10:26], rev(rng1[,3][10:26])), col = alpha("red", 0.2), border = NA)
par(new = TRUE)
plot(bins_mpt, rng1[,2], xlim = c(490, 410), ylim = c(0, 50), type = "l", ylab = "", xlab = "",
     col = "red", axes = FALSE)
par(new = TRUE)
plot(bins_mpt, rng2[,2], xlim = c(490, 410), ylim = c(0, 50), type = "n", axes = FALSE, xlab = "",
     ylab = "", col = "blue")
polygon(c(bins_mpt[10:26], rev(bins_mpt[10:26])), c(rng2[,1][10:26], rev(rng2[,3][10:26])), col = alpha("blue", 0.2), border = NA)
par(new = TRUE)
plot(bins_mpt[10:26], rng2[,2][10:26], xlim = c(490, 410), ylim = c(0, 50), type = "l", axes = FALSE, xlab = "",
     ylab = "", col = "blue")
legend(x = 427, y = 32, lty = 1, c("Original", "Revised"), bty = "n", col = c(2, 4))
dev.off()

# collection age cross plot
cairo_pdf("Plots/Fig_7_Cross.pdf", width = 15, height = 12)
par(mfrow = c(1, 2))
par(mar = c(5, 5, 1, 0.5))
plot(crossf$max_ma, crossf$FAD2, xlim = c(470, 430), ylim = c(570, 0), col = "red", pch = 16,
     main = "", xlab = "Revised FAD", ylab = "Original FAD")
par(mar = c(5, 0.5, 1, 5))
plot(crossl$min_ma, crossl$LAD2, xlim = c(470, 410), ylim = c(570, 0), col = "blue", pch = 16,
     main = "", yaxt = "n", ylab = "", xlab = "Revised LAD")
axis(4)
mtext("Original LAD", line = 2.5, side = 4)
dev.off()



# DENSITY THEORY PLOT #################################################################################
#
# Quick plot using simulated data of how density distributions are constructed from occurrence ranges #
#
# draw 20 random samples with ages from 2 to 20
occs <- rnorm(40, mean = 10, sd = 2)
# draw random upper and lower bounds from +- 2
occs2 <- round(cbind.data.frame(occs, occs + (rnorm(40, mean = 2, sd = 1)),
                                occs - (rnorm(40, mean = 2, sd = 1))), digits = 2)
occs2[,4] <- "gen"
colnames(occs2) <- c("mpt", "max_ma", "min_ma", "genus")
occs2 <- occs2[order(occs2$mpt),]
occs2[1,3] <- 0
occs3 <- occs2
occs3[,4] <- "gen2"
occs4 <- rbind.data.frame(occs2, occs3)
dtest <- densify(occs4)

# plot
cairo_pdf("Plots/Fig_2_Theory.pdf", width = 5, height = 9)
par(fig = c(0, 1, 0.5, 1))
par(mar = c(2, 4.5, 1, 4.5))
plot(c(0, max(ceiling(occs4$max_ma))), c(0, max(ceiling(occs4$max_ma))),
     ylim = c(0, nrow(occs2)), xlim = c(max(ceiling(occs4$max_ma)), 0), type = "n",
     xlab = "", ylab = "Occurrence stratigraphic ranges", yaxt = "n")
for(i in 1:nrow(occs2)) {
  segments(x0 = occs2[i,2], x1 = occs2[i,3], y0 = i, y1 = i)
}
par(fig = c(0, 1, 0, 0.5))
par(mar = c(4.5, 4.5, 1, 4.5))
par(new = T)
plot(as.numeric(dimnames(dtest$kdensity)[[1]]), c(0, dtest$kdensity[2:(nrow(dtest$kdensity) - 1), 1], 0),
     type = "l", xlab = "Time (Ma)", ylab = "Density", xlim = c(max(ceiling(occs4$max_ma)), 0))
polygon(as.numeric(dimnames(dtest$kdensity)[[1]]),
        c(0, dtest$kdensity[2:(nrow(dtest$kdensity) - 1),1], 0),
        col = "grey95")
par(new = T)
plot(as.numeric(dimnames(dtest$histogram)[[1]]), dtest$histogram[,1], type = "s", col = 2,
     axes = FALSE, ylab = "", xlab = "", xlim = c(max(ceiling(occs4$max_ma)), 0))
legend("topright", legend = c("histogram", "kernel density"), lty = 1,
       col = c("red", "black"), bty = "n")
axis(4)
mtext("Frequency", side = 4, line = 2.5)
dev.off()



# PACMACRO ############################################################################################
#
# Apply Pacmacro profiling to the PBDB database, with breakpoint analysis of the tail threshold       #
# sensitivity, the flag against trimmed ages                                                          #
#
# load object
if(!all(c("pbdb") %in% ls())) {
  pbdb <- readRDS("RData/save1.RData")
}
# pacman at various thresholds
pacman <- pacmacro_ranges(x = pbdb, rank = "genus", top = 5, bottom = 5,
                                 tail.flag = seq(from = 0.01, to = 0.9, by = 0.01))
c(sum(pacman$kdensity$tflag0.2), sum(pacman$kdensity$tflag0.3),
  sum(pacman$kdensity$tflag0.4), sum(pacman$kdensity$tflag0.5),
  sum(pacman$kdensity$tflag0.6), sum(pacman$kdensity$tflag0.8)) / length(unique(pbdb$genus))

# plot sensitivity of threshold
foo <- apply(pacman[[2]][,5:ncol(pacman[[2]])], 2, sum)
seq_tail <- seq(from = 0.01, to = 0.9, by = 0.01)
cairo_pdf("Plots/Fig_S2_Tails.pdf", width = 10, height = 8)
par(mfrow = c(1, 2))
par(mar = c(5, 5, 1, 1))
par(xpd = TRUE)
plot(seq_tail, foo, xlab = "Tail proportion", ylab = "Flagged tails", ylim = c(0, 2500))
plot(segmented(lm(foo ~ seq_tail), npsi = 1), axes = FALSE, xlab = "", ylab = "", col = 1, xaxt = "n",
     yaxt = "n", ylim = c(0, 3000))
par(new = TRUE)
plot(segmented(lm(foo ~ seq_tail), npsi = 2), axes = FALSE, xlab = "", ylab = "", col = 2, xaxt = "n",
     yaxt = "n", ylim = c(0, 3000))
par(new = TRUE)
plot(segmented(lm(foo ~ seq_tail), npsi = 3), axes = FALSE, xlab = "", ylab = "", col = 3, xaxt = "n",
     yaxt = "n", ylim = c(0, 3000))
par(new = TRUE)
plot(segmented(lm(foo ~ seq_tail), npsi = 4), axes = FALSE, xlab = "", ylab = "", col = 4, xaxt = "n",
     yaxt = "n", ylim = c(0, 3000))
axis(1, col = "white", at = c(0, 0.2, 0.4, 0.6, 0.8), lwd = 2, col.axis = "white")
axis(2, col = "white", at = c(0, 2000, 4000, 6000, 8000), lwd = 2, col.axis = "white")
rect(-0.07, -100, -0.2, 19000, col = "white", border = "white")
rect(-0.1, -1200, 0.9, -1800, col = "white", border = "white")
par(new = TRUE)
plot(segmented(lm(foo ~ seq_tail), npsi = 5), axes = FALSE, xlab = "Estimated breakpoint",
     ylab = "Flagged tails", col = 5, xaxt = "n", yaxt = "n", ylim = c(0, 3000))
rect(0, -500, 0.9, -720, col = "white", border = "white")
legend("topright", lty = 1, col = 1:5, bty = "n",
       legend = c("1 breakpoints", "2 breakpoints", "3 breakpoints", "4 breakpoints", "5 breakpoints"))
dev.off()

# extract revised occurrence ranges
trimmed_ranges <- pacman$kdensity
# where tails have not been flagged, take the original, untruncated range
trimmed_ranges[which(trimmed_ranges$tflag0.4 == 1),1:2] <-
  trimmed_ranges[which(trimmed_ranges$tflag0.4 == 1),3:4]
trimmed_ranges <- cbind.data.frame(rownames(trimmed_ranges),
                                   trimmed_ranges[,c("FAD", "LAD", "tflag0.4")])
colnames(trimmed_ranges)[1]<-"genus" ##new added by Lin to make following line work 
trimmed_ranges$class <- pbdb$class[match(trimmed_ranges$genus, pbdb$genus)]
colnames(trimmed_ranges) <- c("genus", "max_ma", "min_ma", "trimmed", "class")

# apply the range checking function, using the revised range data
pac_flag <- flag_ranges(x = pbdb, y = trimmed_ranges, xcols <- c("genus", "max_ma", "min_ma"))
pbdb$age_flag_pac <- pac_flag$occurrence$status

#save objects
saveRDS(pbdb, "RData/save2.RData")
saveRDS(pacman, "RData/pacman.RData")
saveRDS(pac_flag, "RData/pac_flag.RData")



# INTERPEAK METHOD ####################################################################################
#
# Calculate class-wise genus durations to identify genus-specific interpeak thresholds, along with a  #
# suitable default value to use for genera without assigned classes, then do interpeak method. Also   #
# calculate density distributions for the original and interpeak thresholded genera for plotting      #
#
# load object
if(!all(c("pbdb") %in% ls())) {
  pbdb <- readRDS("RData/save2.RData")
  sepkoski <- readRDS("RData/sepkoski.RData")
}

# derive group-wise average genus durations
class_dur_p <- as.data.frame(do.call(rbind, tapply(pbdb$FAD2 - pbdb$LAD2, INDEX = pbdb$class,
                                                   function(x) {c(median = median(x), mean = mean(x))}
                                                   )))
# derive group-wise average genus durations
class_dur_s <- as.data.frame(do.call(rbind, tapply(sepkoski$RANGE_BASE - sepkoski$RANGE_TOP,
                                                   INDEX = sepkoski$CLASS, function(x) {
  c(median = median(x), mean = mean(x))
})))

# combine datasets of averages and overwrite missing sepkoski medians with pbdb medians
class_dur <- data.frame(class = rownames(class_dur_p), class_dur_p$median, class_dur_p$mean)
colnames(class_dur) <- c("class", "p_median", "p_mean")
class_dur$s_median <- class_dur_s$median[match(class_dur$class, rownames(class_dur_s))]
class_dur$s_mean <- class_dur_s$mean[match(class_dur$class, rownames(class_dur_s))]
class_dur$f_median <- class_dur$s_median
class_dur$f_mean <- class_dur$s_mean
class_dur[is.na(class_dur$s_median),6:7] <- class_dur[is.na(class_dur$s_median),2:3]
class_dur <- class_dur[order(class_dur$f_median),]

# derive vector of thresholds, with a default of 15 where class assignments are missing
gen_class <- unique(pbdb[,c("class", "genus")])
gen_class <- gen_class[!is.na(gen_class$genus),]
gen_class <- gen_class[order(gen_class$genus),]
vals <- class_dur$f_median[match(gen_class$class, class_dur$class)]
vals[is.na(vals)] <- 15
vals[vals < 1] <- 15
vals <- cbind.data.frame(gen_class$genus, vals)

# analysis
ab_mat <- densify(pbdb)
t1 <- ab_mat$histogram
t2 <- ab_mat$kdensity
cp <- threshold_ranges(x = pbdb, thresh = vals)
pbdb$genus2 <- cp$data

# density ranges for split genera
dp <- densify(x = pbdb, rank = "genus2")
d1 <- dp$histogram
d2 <- dp$kdensity

# distribution of ranges for split taxa
pbdb_ranges <- age_ranges(pbdb)
sp_ranges <- pbdb_ranges[match(unlist(splits), pbdb_ranges$taxon),]
sp_ranges$diff <- sp_ranges$FAD - sp_ranges$LAD
sp_ranges$nsplit <- foo2[match(sp_ranges$taxon, names(foo2))]
cols <-  colorRampPalette(c("#000099", "#00FEFF", "#45FE4F","#FCFF00", "#FF9400", "#FF3100"))(256)
dsplits <- unlist(tapply(sp_ranges$diff, sp_ranges$nsplit, function(x) {
  cols[col2rgb(densCols(x, colramp = colorRampPalette(c("black", "white"))))[1,] + 1L]
}))

# plot split distributions
cairo_pdf("Plots/Fig_S5_Splits.pdf", width = 8, height = 8)
par(mar = c(5, 5, 1, 5))
plot(density(pbdb_ranges$FAD - pbdb_ranges$LAD, from = 0)$x + 1,
     density(pbdb_ranges$FAD - pbdb_ranges$LAD, from = 0)$y, log = "x", type = "l", xlim = c(1, 50),
     xlab = "Genus duration (Ma)", ylab = "Genus duration density")
polygon(c(1, density(pbdb_ranges$FAD - pbdb_ranges$LAD, from = 0)$x + 1),
        c(0, density(pbdb_ranges$FAD - pbdb_ranges$LAD, from = 0)$y), col = "grey95")
par(new = TRUE)
plot(sp_ranges$diff, sp_ranges$nsplit, log = "x", col = alpha(dsplits, 0.3), pch = 16, xlab = "",
     ylab = "", xlim = c(1, 50), axes = FALSE)
axis(4)
mtext("Thresholded groups", side = 4, cex = 1, line = 3)
dev.off()

# histograms supporting the default of 15
cairo_pdf("Plots/Fig_S3_Class_Medians.pdf", width = 10, height = 10)
par(mfrow = c(2, 2))
par(mar = c(5, 5, 2, 2))
hist(class_dur$p_median, main = "", xlab = "Class-wise median genus duration", col = "grey90")
text(25, 80, "A", cex = 2)
hist(class_dur$s_median, main = "", xlab = "Class-wise median genus duration", col = "grey90")
text(25, 20, "B", cex = 2)
hist(class_dur$f_median, main = "", xlab = "Class-wise median genus duration", col = "grey90")
text(25, 40, "C", cex = 2)
plot(density(class_dur$f_median, from = 0), main = "", xlab = "Class-wise median genus duration",
     frame.plot = FALSE)
text(25, 0.08, "D", cex = 2)
dev.off()

#save objects
saveRDS(pbdb, "RData/save3.RData")
saveRDS(cp, "RData/cp.RData")
saveRDS(dp, "RData/dp.RData")
rm(gen_class, class_dur, class_dur_s, class_dur_p, vals)


# RATE ANALYSES #######################################################################################
#
# Calculate extinction and speciation rates using the uncorrected and uncorrected data sets at        #
# five million year intervals with divDyn to highlight the effect of the cleaning                     #
#
# load object
if(!all(c("pbdb") %in% ls())) {
  pbdb <- readRDS("RData/save3.RData")
  sepkoski <- readRDS("RData/sepkoski.RData")
  pacman <- readRDS("RData/pacman.RData")
  pac_flag <- readRDS("RData/pac_flag.RData")
}
# trim to taxa in Sepkoski
#pbdb <- pbdb[which(pbdb$kingdom == "Animalia"),]
pbdb <- pbdb[(pbdb$class %in% sepkoski$CLASS | pbdb$order %in% sepkoski$ORDER | pbdb$genus %in% sepkoski$GENUS),]

# midpoints
pbdb$mpt <- pbdb$max_ma - ((pbdb$max_ma - pbdb$min_ma) / 2)
pbdb$mpt2 <- pbdb$FAD2 - ((pbdb$FAD2 - pbdb$LAD2) / 2)

# rates
rates <- divDyn(pbdb, tax = "genus", age = "mpt", breaks = seq(from = 545, to = 0, by = -5))
rates3 <- divDyn(pbdb, tax = "genus", age = "mpt2", breaks = seq(from = 545, to = 0, by = -5))
rates2 <- divDyn(pbdb, tax = "genus2", age = "mpt2", breaks = seq(from = 545, to = 0, by = -5))

# plot
cairo_pdf("Plots/Fig_8_Phanerozoic.pdf")
epochs <- c(GTS2020$FAD[which(GTS2020$Type == "ICS Epoch")], 0)
par(fig = c(0, 1, 0.55, 1))
par(mar = c(0.5, 5, 1, 1))
plot(NA, NA, xlim = c(490, 400), xaxt = "n",
     type = "l", xlab = "", ylim = c(-1, 1.7), ylab = "Diversification rate")
cols <- rep(c("grey98", "grey96"), 100)
lapply(1:(length(epochs) - 1), function(x) {
  rect(epochs[x], -1, epochs[x + 1], 1.7, border = cols[x], col = cols[x])
})
abline(v = 443, lty = 2)
abline(v = 372.2, lty = 2)
abline(v = 251.9, lty = 2)
abline(v = 201.3, lty = 2)
abline(v = 66, lty = 2)
lines(rates$mpt, rates$ori2f3 - rates$ext2f3, col = 1)
lines(rates2$mpt2, rates2$ori2f3 - rates2$ext2f3, col = 2)
lines(rates3$mpt2, rates3$ori2f3 - rates3$ext2f3, col = 3)
axis(1, labels = F)

par(new = TRUE)
par(fig = c(0, 1, 0, 0.55))
par(mar = c(5, 5, 0.5, 1))
plot(NA, NA, xlim = c(490, 400), type = "l",
     ylim = c(0, 2000), ylab = "Diversity", xlab = "Time (Ma)")
lapply(1:(length(epochs) - 1), function(x) {
  rect(epochs[x], 0, epochs[x + 1], 5500, border = cols[x], col = cols[x])
})
abline(v = 443, lty = 2)
abline(v = 372.2, lty = 2)
abline(v = 251.9, lty = 2)
abline(v = 201.3, lty = 2)
abline(v = 66, lty = 2)
lines(rates$mpt, rates$divCSIB, col = 1)
lines(rates2$mpt2, rates2$divCSIB, col = 2)
lines(rates3$mpt2, rates3$divCSIB, col = 3)
dev.off()



# DENSITY PROFILE METHOD PLOTS ########################################################################
#
# Major section of figure plotting for empirical density distributions along with the impact of       #
# Pacmacro and interpeak thresholding in the data for selected examples                               #
#
# load
if(!all(c("pbdb", "sepkoski") %in% ls())) {
  pbdb <- readRDS("RData/save2.RData")
  range_comp_pre <- readRDS("RData/range_comp_pre.RData")
  range_comp_post <- readRDS("RData/range_comp_post.RData")
}

# types of density profiles
cairo_pdf("Plots/Fig_3_Densities-2.pdf", width = 10, height = 10)
layout(matrix(c(1:4), byrow = TRUE, ncol = 2), widths = 1, heights = c(0.93, 1))
par(mar = c(2, 5, 1, 3))
plot(as.numeric(dimnames(t2)[[1]]),
     t2[,which(dimnames(t2)[[2]] == "Lingula")],
     type = "l", xlim = c(470, 410),
     ylab = "Density", xlab = "")
polygon(as.numeric(dimnames(t2)[[1]]),
        c(0, t2[2:(nrow(t2) - 1),which(dimnames(t2)[[2]] == "Lingula")], 0),
        col = "grey95")
par(new = TRUE)
plot(as.numeric(dimnames(t1)[[1]]),
     t1[,which(dimnames(t1)[[2]] == "Lingula")],
     type = "l", xlim = c(470, 410),
     col = "red", axes = FALSE, xlab = "", ylab = "")
legend("topright", legend = c("histogram", "kernel density"), lty = 1,
       col = c("red", "black"), bty = "n")
axis(4)
text(468, 95, "A", cex = 2)
par(mar = c(2, 3, 1, 5))
plot(as.numeric(dimnames(t2)[[1]]),
     t2[,which(dimnames(t2)[[2]] == "Diplochone")],  #Waptia
     type = "l", xlim = c(470, 410),
     ylab = "", xlab = "")
polygon(as.numeric(dimnames(t2)[[1]]),
        c(0, t2[2:(nrow(t2) - 1),which(dimnames(t2)[[2]] == "Diplochone")], 0),#Waptia
        col = "grey95")
par(new = TRUE)
plot(as.numeric(dimnames(t1)[[1]]),
     t1[,which(dimnames(t1)[[2]] == "Diplochone")],#Waptia
     type = "l", xlim = c(470, 410),
     col = "red", axes = FALSE, xlab = "", ylab = "")
axis(4)
text(468, 0.95, "B", cex = 2)
mtext("Frequency", side = 4, line = 2.5, cex = 0.8)
par(mar = c(5, 5, 1, 3))
plot(as.numeric(dimnames(t2)[[1]]),
     t2[,which(dimnames(t2)[[2]] == "Zygospiraella")],#Caririemys
     type = "l", xlim = c(470, 410),
     ylab = "Density", xlab = "Time (Ma)")
polygon(as.numeric(dimnames(t2)[[1]]),
        c(0, t2[2:(nrow(t2) - 1),which(dimnames(t2)[[2]] == "Zygospiraella")], 0),#Caririemys
        col = "grey95")
par(new = TRUE)
plot(as.numeric(dimnames(t1)[[1]]),
     t1[,which(dimnames(t1)[[2]] == "Zygospiraella")],#Caririemys
     type = "l", xlim = c(470, 410),
     col = "red", axes = FALSE, xlab = "", ylab = "")
axis(4)
text(468, 60, "C", cex = 2)
par(mar = c(5, 3, 1, 5))
plot(as.numeric(dimnames(t2)[[1]]),
     t2[,which(dimnames(t2)[[2]] == "Cryptogoleus")],#Nanochilina
     type = "l", xlim = c(470, 410),
     ylab = "", xlab = "Time (Ma)")
polygon(as.numeric(dimnames(t2)[[1]]),
        c(0, t2[2:(nrow(t2) - 1),which(dimnames(t2)[[2]] == "Cryptogoleus")], 0),#Nanochilina
        col = "grey95")
par(new = TRUE)
plot(as.numeric(dimnames(t1)[[1]]),
     t1[,which(dimnames(t1)[[2]] == "Cryptogoleus")],#Nanochilina
     type = "l", xlim = c(470, 410),
     col = "red", axes = FALSE, xlab = "", ylab = "")
axis(4)
text(468, 1, "D", cex = 2)
mtext("Frequency", side = 4, line = 2.5, cex = 0.8)
dev.off()

# applied density method plots
cairo_pdf("Plots/Fig_4_Solutions.pdf", height = 10, width = 10)
layout(matrix(c(1:4), byrow = TRUE, ncol = 2), widths = 1, heights = c(0.93, 1))
par(mar = c(2, 5, 1, 3))
plot(as.numeric(dimnames(t2)[[1]]),
     t2[,which(dimnames(t2)[[2]] == "Batostomellina")],#Lithostrotion
     type = "l", xlim = c(470, 410),
     ylab = "Density", xlab = "Time (Ma)")
polygon(as.numeric(dimnames(t2)[[1]]),
        c(0, t2[2:(nrow(t2) - 1),which(dimnames(t2)[[2]] == "Batostomellina")], 0),#Lithostrotion
        col = "grey95")
par(new = TRUE)
plot(as.numeric(dimnames(t1)[[1]]),
     t1[,which(dimnames(t1)[[2]] == "Batostomellina")],#Lithostrotion
     type = "l", xlim = c(470, 410),
     col = "red", axes = FALSE, xlab = "", ylab = "")
sigp <- cp$peaks$profile_all[[which(names(cp$peaks$profile_all) == "Batostomellina")]]#Lithostrotion
sigp <- sigp[seq(from = 1, to = length(sigp), by = 2)]
abline(v = as.numeric(names(sigp)), col = "grey85")
sigp <- cp$peaks$profile_ms[[which(names(cp$peaks$profile_ms) == "Batostomellina")]]#Lithostrotion
sigp <- sigp[seq(from = 1, to = length(sigp), by = 2)]
abline(v = as.numeric(names(sigp)), col = "blue", lty = 2)
axis(4)
text(470, 110, "A", cex = 2)
legend("topright", legend = c("histogram", "kernel density", "peak", "significant peak"), lty = c(1, 1, 1, 2),
       col = c("red", "black", "grey85", "blue"), bg = "white")
par(mar = c(2, 3, 1, 5))
plot(as.numeric(dimnames(t2)[[1]]),
     t2[,which(dimnames(t2)[[2]] == "Lingula")],
     type = "l", xlim = c(470, 410),
     ylab = "", xlab = "Time (Ma)")
polygon(as.numeric(dimnames(t2)[[1]]),
        c(0, t2[2:(nrow(t2) - 1),which(dimnames(t2)[[2]] == "Lingula")], 0),
        col = "grey95")
par(new = TRUE)
plot(as.numeric(dimnames(t1)[[1]]),
     t1[,which(dimnames(t1)[[2]] == "Lingula")],
     type = "l", xlim = c(470, 410),
     col = "red", axes = FALSE, xlab = "", ylab = "")
sigp <- cp$peaks$profile_all[[which(names(cp$peaks$profile_all) == "Lingula")]]
sigp <- sigp[seq(from = 1, to = length(sigp), by = 2)]
abline(v = as.numeric(names(sigp)), col = "grey85")
sigp <- cp$peaks$profile_ms[[which(names(cp$peaks$profile_all) == "Lingula")]]
sigp <- sigp[seq(from = 1, to = length(sigp), by = 2)]
abline(v = as.numeric(names(sigp)), col = "blue", lty = 2)
axis(4)
mtext("Frequency", side = 4, line = 2.5, cex = 0.8)
legend("topright", legend = c("histogram", "kernel density", "peak", "significant peak"), lty = c(1, 1, 1, 2),
       col = c("red", "black", "grey85", "blue"), bg = "white")
text(470, 107, "B", cex = 2)

par(mar = c(5, 5, 1, 3))
plot(as.numeric(dimnames(t2)[[1]]),
     t2[,which(dimnames(t2)[[2]] == "Batostomellina")],#Lithostrotion
     type = "l", xlim = c(470, 410),
     ylab = "Density", xlab = "Time (Ma)")
polygon(as.numeric(dimnames(t2)[[1]]),
        c(0, t2[2:(nrow(t2) - 1),which(dimnames(t2)[[2]] == "Batostomellina")], 0),#Lithostrotion
        col = "grey95")
polygon(c(as.numeric(dimnames(t2)[[1]])[1949], as.numeric(dimnames(t2)[[1]])[1949:2039], as.numeric(dimnames(t2)[[1]])[2039]),
        c(0, t2[1949:2039, which(dimnames(t2)[[2]] == "Batostomellina")], 0),#Lithostrotion
        col = "palegreen2")
par(new = TRUE)
plot(as.numeric(dimnames(t1)[[1]]),
     t1[,which(dimnames(t1)[[2]] == "Batostomellina")],#Lithostrotion
     type = "l", xlim = c(470, 410),
     col = "red", axes = FALSE, xlab = "", ylab = "")
legend("topright", pch = 15, col = c("grey85", "palegreen2"), legend = c("Tail range", "Trimmed range (95%)"), bty = "n")
axis(4)
text(470, 110, "C", cex = 2)

par(mar = c(5, 3, 1, 5))
plot(as.numeric(dimnames(d2)[[1]]),
     d2[,which(dimnames(d2)[[2]] == "Lingula_1/9")],
     type = "l", xlim = c(470, 410),
     ylab = "", xlab = "Time (Ma)", col = 2)
polygon(as.numeric(dimnames(d2)[[1]]),
        c(0, d2[2:(nrow(d2) - 1),which(dimnames(d2)[[2]] == "Lingula_1/9")], 0),
        col = "grey95")
polygon(as.numeric(dimnames(d2)[[1]]),
        c(0, d2[2:(nrow(d2) - 1),which(dimnames(d2)[[2]] == "Lingula_2/9")], 0),
        col = "lightblue1")
polygon(as.numeric(dimnames(d2)[[1]]),
        c(0, d2[2:(nrow(d2) - 1),which(dimnames(d2)[[2]] == "Lingula_3/9")], 0),
        col = "grey95")
polygon(as.numeric(dimnames(d2)[[1]]),
        c(0, d2[2:(nrow(d2) - 1),which(dimnames(d2)[[2]] == "Lingula_4/9")], 0),
        col = "lightblue1")
polygon(as.numeric(dimnames(d2)[[1]]),
        c(0, d2[2:(nrow(d2) - 1),which(dimnames(d2)[[2]] == "Lingula_5/9")], 0),
        col = "grey95")
polygon(as.numeric(dimnames(d2)[[1]]),
        c(0, d2[2:(nrow(d2) - 1),which(dimnames(d2)[[2]] == "Lingula_6/9")], 0),
        col = "lightblue1")
polygon(as.numeric(dimnames(d2)[[1]]),
        c(0, d2[2:(nrow(d2) - 1),which(dimnames(d2)[[2]] == "Lingula_7/9")], 0),
        col = "grey95")
polygon(as.numeric(dimnames(d2)[[1]]),
        c(0, d2[2:(nrow(d2) - 1),which(dimnames(d2)[[2]] == "Lingula_8/9")], 0),
        col = "lightblue1")
polygon(as.numeric(dimnames(d2)[[1]]),
        c(0, d2[2:(nrow(d2) - 1),which(dimnames(d2)[[2]] == "Lingula_9/9")], 0),
        col = "grey95")
par(new = T)
plot(as.numeric(dimnames(t2)[[1]]),
     t2[,which(dimnames(t2)[[2]] == "Lingula")],
     type = "l", xlim = c(470, 410),
     ylab = "", xlab = "", col = 2, axes = FALSE)
legend("topright", lty = 1, col = c(2, 1), legend = c("Original density", "Thresholded groups"), bty = "n")
axis(4)
mtext("Density", side = 4, line = 2.5, cex = 0.8)
text(470, 1, "D", cex = 2)
dev.off()



# TABULATIONS #########################################################################################
#
# Tabulations of error proportions used in the paper. Most values were copied over by hand aside for  #
# the large tables for class-wise error rates in the supplement                                       #
#
# check for objects
if(!all(c("pbdb", "sepkoski", "range_comp_pre", "range_comp_post", "pac_flag", "pacman") %in% ls())) {
  pbdb <- readRDS("RData/save3.RData")
  sepkoski <- readRDS("RData/sepkoski2.RData")
  range_comp_pre <- readRDS("RData/range_comp_pre.RData")
  range_comp_post <- readRDS("RData/range_comp_post.RData")
  pacman <- readRDS("RData/pacman.RData")
  pac_flag <- readRDS("RData/pac_flag.RData")
}

# tallies of genera per class
cfreq <- tapply(pbdb$genus, pbdb$class, function(x) {length(unique(x))})
cfreq <- cfreq[order(cfreq, decreasing = TRUE)]
sfreq <- tapply(sepkoski$GENUS, sepkoski$CLASS, function(x) {length(unique(x))})
sfreq <- sfreq[order(sfreq, decreasing = TRUE)]

# sepkoski taxa error types pre resolution
table(range_comp_pre$taxon$status) / sum(table(range_comp_pre$taxon$status))
table(range_comp_post$taxon$status) / sum(table(range_comp_post$taxon$status))

# sepkoski occs error types post resolution (ignoring unchecked -000- taxa)
foo <- range_comp_pre$occurrence$status[!range_comp_pre$occurrence$status == "000"]
table(foo) / sum(table(foo))
foo2 <- range_comp_post$occurrence$status[!range_comp_post$occurrence$status == "000"]
table(foo2) / sum(table(foo2))

# sepkoski errors class wise
errs <- pbdb[which(pbdb$genus %in% sepkoski$GENUS),]
errs <- errs[!is.na(errs$genus),]
errs2 <- errs[!errs$age_flag_post %in% c("000", "R1R"),]
errs <- errs[!errs$age_flag_pre %in% c("000", "R1R"),]
seppre_clades <- unlist(tapply(errs$genus, errs$class, function(x) {length(unique(x))}))
seppost_clades <- unlist(tapply(errs2$genus, errs2$class, function(x) {length(unique(x))}))

# pacmacro ranges taxa error types (ignoring valid -1R1- taxa as these did not
# have any ranges adjusted)
table(pac_flag$taxon$status) / sum(table(pac_flag$taxon$status)[1:5])

# pacmacro ranges occs error types (percentage of errors tabulated only, i.e. occs for
# taxa with adjusted ranges)
table(pac_flag$occurrence$status) / sum(table(pac_flag$taxon$status)[2:6])

# tallies of pacmacro trimmed genera per PBDB class
trimmed_ranges <- pacman$kdensity
# where tails have not been flagged, take the original, untruncated range
trimmed_ranges[which(trimmed_ranges$tflag0.4 == 1),1:2] <-
  trimmed_ranges[which(trimmed_ranges$tflag0.4 == 1),3:4]
trimmed_ranges <- cbind.data.frame(rownames(trimmed_ranges),
                                   trimmed_ranges[,c("FAD", "LAD", "tflag0.4")])
trimmed_ranges$class <- pbdb$class[match(trimmed_ranges[,1], pbdb$genus)]
colnames(trimmed_ranges) <- c("genus", "max_ma", "min_ma", "trimmed", "class")
pac_clades <- table(trimmed_ranges$class[trimmed_ranges$trimmed == 1])
pac_clades <- pac_clades[order(pac_clades, decreasing = TRUE)]

# tallies of numbers of interpeak splits at the genus level
foo <- unlist(lapply(strsplit(pbdb$genus2, split = "_"), function(x) {x[2]}))
foo <- as.numeric(unlist(lapply(strsplit(foo, split = "/"), function(x) {x[2]})))
foo2 <- tapply(foo, pbdb$genus, max)
table(foo2)

# tallies of interpeak splits on a higher taxonomic basis (class level)
splits <- lapply(2:max(foo2), function(x) {
  unique(unlist(lapply(strsplit(grep(paste0("/", x), pbdb$genus2, value = TRUE), split = "_"),
                       function(y) {y[1]})))
})
names(splits) <- as.character(2:max(foo2))
splits2 <- unlist(splits)
splits2 <- cbind.data.frame(splits2, pbdb$class[match(splits2, pbdb$genus)])
interpeak_clades <- table(splits2[,2])
interpeak_clades <- interpeak_clades[order(interpeak_clades, decreasing = TRUE)]

# method clade-wise error prevalence
combined <- unique(c(names(pac_clades), names(interpeak_clades),
                     names(seppre_clades), names(seppost_clades)))
combined <- combined[order(combined)]
combined <- cbind.data.frame(combined, pac_clades[combined], interpeak_clades[combined],
                             seppre_clades[combined], seppost_clades[combined])[,c(1, 3, 5, 6, 7)]
combined$pfreq <- cfreq[combined[,1]]
combined$sfreq <- sfreq[combined[,1]]
colnames(combined) <- c("class", "per_pac", "per_itp", "per_spre", "per_spost", "ngenpbdb", "ngensep")
combined[,2] <- (combined$per_pac / combined$ngenpbdb) * 100
combined[,3] <- (combined$per_itp / combined$ngenpbdb) * 100
combined[,4] <- (combined$per_spre / combined$ngensep) * 100
combined[,5] <- (combined$per_spost / combined$ngensep) * 100

combined[order(combined$per_spre, decreasing = TRUE),][!is.na(combined$per_spre[order(combined$per_spre, decreasing = TRUE)]),]
combined[order(combined$per_spost, decreasing = TRUE),][!is.na(combined$per_spost[order(combined$per_spost, decreasing = TRUE)]),]
combined[order(combined$per_pac, decreasing = TRUE),][!is.na(combined$per_pac[order(combined$per_pac, decreasing = TRUE)]),]
combined[order(combined$per_itp, decreasing = TRUE),][!is.na(combined$per_itp[order(combined$per_itp, decreasing = TRUE)]),]

combined$higher <- pbdb$phylum[match(combined$class, pbdb$class)]
combined$higher2 <- pbdb$kingdom[match(combined$higher, pbdb$phylum)]
combined$higher[which(combined$higher2 == "Plantae")] <- "Plantae"
combined <- combined[,c("higher", "class", "ngensep", "per_spre", "per_spost", "ngenpbdb", "per_pac", "per_itp")]
combined <- combined[order(combined$higher, combined$ngenpbdb, method = "radix",
                           decreasing = c(FALSE, TRUE)),]

c1 <- combined[,1:5]
c1 <- c1[!is.na(c1$ngensep),]
c1 <- c1[order(c1$higher, c1$ngensep, method = "radix", decreasing = TRUE),]
c1[3:5] <- round(c1[,3:5], digits = 1)
write.csv(c1, "Data/sep_classes.csv", row.names = FALSE)

c2 <- combined[,c(1, 2, 6:8)]
c2 <- c2[!is.na(c2$ngenpbdb),]
c2 <- c2[order(c2$higher, c2$ngenpbdb, method = "radix", decreasing = TRUE),]
c2[3:5] <- round(c2[,3:5], digits = 1)
write.csv(c2, "Data/pbdb_classes.csv", row.names = FALSE)

cairo_pdf("Plots/Fig_S6_Comparison.pdf", width = 8, height = 8)
plot(combined$ngenpbdb, combined$per_pac, col = alpha(1, 0.5), pch = 16, xlim = c(1, 14000),
     log = "x", ylim = c(0, 100), xlab = "Class-wise genera (n)", ylab = "Class-wise error proportion")
par(new = TRUE)
plot(combined$ngenpbdb, combined$per_itp, col = alpha(2, 0.5), pch = 16, xlim = c(1, 14000),
     log = "x", ylim = c(0, 100), axes = FALSE, ylab = "", xlab = "")
par(new = TRUE)
plot(combined$ngensep, combined$per_spre, col = alpha("yellow", 0.5), pch = 16, xlim = c(1, 14000),
     log = "x", ylim = c(0, 100), axes = FALSE, ylab = "", xlab = "")
par(new = TRUE)
plot(combined$ngensep, combined$per_spost, col = alpha(4, 0.5), pch = 16, xlim = c(1, 14000),
     log = "x", ylim = c(0, 100), axes = FALSE, ylab = "", xlab = "")
legend("topright", pch = 16, col = alpha(c("black", "red", "yellow", "blue"), 0.5),
       c("Pacmacro", "Interpeak", "Sepkoski (pre)", "Sepkoski (post)"), bty = "n")
dev.off()

write.csv(pbdb, "Data/postclean_PBDB.csv", row.names = FALSE)##输出清洗后的数据
## END ################################################################################################
