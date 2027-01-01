#!/usr/bin/env Rscript
# Stage a PROVISIONAL data version: the tables of an existing version (default r36, left untouched) plus ring sizes
# digitized from published figures. Made for model testing and for finding data gaps (JM 2026-12-31).
#
#   *** The added ring sizes were measured by Claude and have NOT been checked by a person. ***
#   Every added row carries status = "provisional", method, confidence (1 guess, 2 fair, 3 good) and its source figure.
#
# Usage: Rscript 42_stage_provisional.R [prefix=p01] [base=r36] [min_conf=1] [notroodon] [nopct] [noindet] [nozero] [noagama] [nomosch]
#   min_conf   leave out added marks below this confidence (2 drops the guesses)
#   notroodon  leave out the troodontids (Garros et al. 2025; published areas turned into circumferences)
#   noindet    leave out the unidentified gorgonopsians (Botha 2025), each animal a unit of its own in the tree
#   nozero     leave out the added bones without any growth mark (no marks need not mean under a year)
#   noagama    leave out Agama impalearis (146 animals, age and body length only)
#   nopct      leave out the bones without a scale (sizes in % of the bone's own size at death)
#   nomosch    humerus of Moschorhinus NMQR 3939: keep the ring sizes of Huttenlocker & Botha-Brink 2013 instead of Botha 2025
# Then e.g.  Rscript 38_fit.R 700 4 t01 0.95 11 p01
#
# Reads   data_clean/<base>_*.csv, <base>_tree.nwk
#         images/step1_broad/rings.csv      one row per growth mark, and one "surface" row per bone (size at death)
#         images/step1_troodon/rings.csv    the same for the troodontids (use = 1: one section per bone)
# Writes  data_clean/<prefix>_{rings,elements,individuals,species_to_tip,excluded}.csv, <prefix>_tree.nwk
#         data_clean/<prefix>_provenance.csv  one row per added bone: source, method, caveat, what it replaced
#
# RULES
#  * Method codes: T line followed; A depth at the authors' arrow, same share of the cortex all round; D mean depth below the
#    surface of a crushed bone drawn in plates; printed = from printed values. Expected error as a length: T 1.6%, A 2.5%
#    (medians, troodontids), more for innermost marks and where outer bone is lost.
#  * Long bones: circumference_mm. Other bones get a dimension of their own (rib_, phalanx_, mtII_, mtIV_circumference_mm),
#    so they are not taken for femora. Without a scale: pct_max_size = % of the bone's own circumference at death.
#  * Bones with a published count but no marks shown one by one enter as count and size at death (kind "cs"; 0 = the authors
#    say there are no marks), as the base tables do.
#  * The size at death enters as zone "periosteal" at age0 = marks + 0.5 (as for Maiasaura); models 36+ do not count it.
#  * A bone that was in the base version as a count (or count and size) is replaced by its ring series; if the old row holds
#    another size measure, only its count is taken out, so no count is used twice.
#  * G = circumferences the authors measured themselves, read off their graph (kulans: with the authors' ages, resorb 0);
#    W = zone widths printed by the authors, same share of the cortex all round (images/step1_troodon/scripts/widths.py);
#    P = strip of the cortex: circumference at death minus 2 pi x depth of the mark (images/step1_troodon/scripts/strips.py).
#  * Lystrosaurus: the base tables hold printed midshaft diameters; here x pi = circumference_mm (outlines agree within about 6%).
#  * Two Orthosuchus rings are left out (JM 2027-01-01): first ring of the fibula (2.2 mm) and of the tibia (6.0 mm) of
#    SAM-PK-K409. Both are smaller than the marrow cavity in the same figures (3.3 and 6.3 mm), so hardly whole
#    circumferences. Waiting to be traced by a person: images/batches/00_priority_orthosuchus/.
#  * Moschorhinus NMQR 3939, humerus: two sizes in print, 74 mm (Botha 2025) and 51.6 mm (Huttenlocker & Botha-Brink 2014, from the
#    area; rings of 43, 47, 51 mm in their paper of 2013). Botha 2025 is used (JM 2027-01-01): size at death and rings from the same
#    section (zone widths, W). Not explained in print; the rest of the skeleton fits the smaller size. docs/source_conflicts.md
suppressMessages({ library(dplyr); library(readr); library(ape); library(tibble) })
a <- commandArgs(trailingOnly=TRUE); flags <- a[grepl("^no", a)]; a <- a[!grepl("^no", a)]
PRE <- ifelse(is.na(a[1]), "p01", a[1]); BASE <- ifelse(is.na(a[2]), "r36", a[2]); MINC <- ifelse(is.na(a[3]), 1, as.numeric(a[3])); stopifnot(PRE != BASE)
root <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)); Sys.getenv("HISTO_ROOT", if (length(f)) normalizePath(file.path(dirname(f[1]), "..")) else getwd()) })
clean <- file.path(root, "data_clean"); rb <- function(f) as.data.frame(read_csv(file.path(clean, paste0(BASE, "_", f)), show_col_types=FALSE, guess_max=5000))
rings <- rb("rings.csv"); els <- rb("elements.csv"); inds <- rb("individuals.csv"); tmap <- rb("species_to_tip.csv"); excl <- rb("excluded.csv"); tree0 <- read.tree(file.path(clean, paste0(BASE, "_tree.nwk")))
if (!"zone" %in% names(rings)) rings$zone <- NA_character_
rings$zone[is.na(rings$zone)] <- "mark"                                                          # no entry = a mark (as in 36_helpers.R)
rings$status <- "base"; rings$method <- NA_character_; rings$confidence <- NA_real_; els$status <- "base"; skip <- function(source, what, why) excl <<- bind_rows(excl, tibble(source=source, what=what, why=why))

# ---- rings taken out ----
out <- rings$species == "Orthosuchus_stormbergi" & rings$individual == "SAM-PK-K409" & rings$age0 == 1 & ((rings$element == "fibula" & rings$size == 2.2) | (rings$element == "tibia" & rings$size == 6))
if (sum(out) != 2) stop("expected the two Orthosuchus rings (fibula 2.2, tibia 6.0), found ", sum(out))
skip("Weiss et al. 2025 (Orthosuchus)", paste(rings$el_id[out], "ring 1,", rings$size[out], "mm", collapse="; "), "smaller than the marrow cavity of the same section; out until traced by a person (JM 2027-01-01)")
rings <- rings[!out, ]

# ---- one bone with two sizes in print: the ring series of the base version gives way to Botha 2025 ----
MO <- "NMQR 3939 | humerus | circumference_mm"; old <- rings$el_id == MO; if (sum(old) != 3 || sum(els$el_id == MO) != 1) stop("expected three rings of the Moschorhinus humerus NMQR 3939, found ", sum(old))
MO_OLD <- paste0("rings ", paste(rings$size[old], collapse=", "), " mm (Huttenlocker & Botha-Brink 2013)")
if (!"nomosch" %in% flags) { skip("Huttenlocker & Botha-Brink 2013 (Moschorhinus)", paste(MO, MO_OLD), "two sizes in print for this bone; Botha 2025 is used (JM 2027-01-01), docs/source_conflicts.md"); rings <- rings[!old, ]; els <- els[els$el_id != MO, ] }

# ---- Lystrosaurus: printed midshaft diameters to circumferences (x pi), so that sizes and the added rings share one measure ----
ly <- grepl("^Lystrosaurus", els$species) & els$dimension == "bone_diameter_mm"
els$size[ly] <- els$size[ly] * pi; els$dimension[ly] <- "circumference_mm"; els$note[ly] <- paste0(ifelse(is.na(els$note[ly]), "", paste0(els$note[ly], "; ")), "printed diameter x pi"); els$el_id[ly] <- paste(els$individual[ly], els$element[ly], els$dimension[ly], sep=" | "); stopifnot(!anyDuplicated(els$el_id))

# ---- added bones ----
rd <- function(p) as.data.frame(read_csv(file.path(root, p), show_col_types=FALSE, col_types=cols(.default="c")))
new <- rd("images/step1_broad/rings.csv") %>% mutate(use="1")
if (!"notroodon" %in% flags) new <- bind_rows(new, rd("images/step1_troodon/rings.csv")) else skip("Garros et al. 2025", "troodontids", "left out (notroodon)")
if ("nomosch" %in% flags) { skip("Botha 2025, Data S2", MO, "left out (nomosch): rings of 2013 kept"); new <- new %>% filter(taxon != "Moschorhinus_kitchingi") }
num <- function(x) suppressWarnings(as.numeric(x))
LONG <- c("femur", "humerus", "ulna", "radius", "tibia", "fibula"); firstword <- function(e) { e <- tolower(e); r <- rep("other", length(e)); for (b in rev(LONG)) r[grepl(b, e)] <- b; r }
new <- new %>% filter(use == "1") %>% mutate(mark=num(mark), circ=num(circ_mm), outline=num(outline_circ_mm), conf=num(confidence), noscale=!is.na(px_per_mm) & px_per_mm == "1", eltype=firstword(element),
  element=ifelse(eltype == "other", tolower(element), eltype),
  dimension=ifelse(noscale, "pct_max_size", ifelse(eltype != "other", "circumference_mm", ifelse(grepl("metatarsal ii$", element), "mtII_circumference_mm", ifelse(grepl("metatarsal iv$", element), "mtIV_circumference_mm", paste0(gsub("[^a-z]", "", element), "_circumference_mm"))))),
  size=ifelse(noscale, 100 * circ / outline, circ))
# specimens under the name the base version uses; a figure without a specimen number gets the genus in front
genus <- sub("_.*", "", new$taxon); sp <- new$specimen
sp <- ifelse(new$taxon == "Lystrosaurus_maccaigi", sub("a$", "", sp), sp)                       # NMQR 796a (tibia) = NMQR 796
new$individual <- ifelse(genus %in% c("Oreophrynella", "Pristimantis") | !grepl("[0-9]{3,}", sp) | grepl("^(Fig|Schucht|Xu|Brum|de B|Troodon)", sp), paste(genus, sp), sp)
if ("noindet" %in% flags) { skip("Botha 2025, Data S2", "unidentified gorgonopsians", "left out (noindet)"); new <- new %>% filter(!grepl("^Gorgonopsia_indet", taxon)) }
if ("nopct" %in% flags) { skip("step1_broad", paste(unique(new$individual[new$noscale]), collapse="; "), "no scale (nopct)"); new <- new %>% filter(!noscale) }
low <- new %>% filter(kind != "surface", conf < MINC); if (nrow(low)) { skip("step1_broad", paste(unique(paste(low$individual, low$element)), collapse="; "), sprintf("%d marks below confidence %g", nrow(low), MINC)); new <- new %>% filter(kind == "surface" | conf >= MINC) }
# only some of the marks are arrowed, next to the surface: their numbers from the published count
first <- c("S26"=10, "S29"=4); key <- ifelse(grepl("^[0-9]+$", new$s), paste0("S", new$s), new$s); new$mark <- new$mark + ifelse(key %in% names(first), first[key] - 1, 0)
RES0 <- c("S1", "S2", "S4", "S17", unique(grep("^K[0-9]+$", new$s, value=TRUE)))               # hatching line or complete record shown by the authors: no inner mark lost
AGED <- grepl("^K[0-9]+$", new$s)                                                                # kulans: the number of the mark IS the age given by the authors (0 = line at birth), also for the size at death
new$el_id <- paste(new$individual, new$element, new$dimension, sep=" | "); new$source <- paste0(new$citation, " [digitized, unchecked]"); new$source[new$method %in% "printed"] <- new$citation[new$method %in% "printed"]
new$aged <- AGED; b <- new %>% mutate(key=key) %>% group_by(el_id) %>% summarise(species=first(taxon), individual=first(individual), element=first(element), dimension=first(dimension), eltype=first(eltype), source=first(na.omit(source)), key=first(key), aged=any(aged), n=sum(kind != "surface"),
  top=suppressWarnings(max(mark[kind != "surface"])), pub=suppressWarnings(max(num(gsub("[^0-9]", "", count_published)))), atleast=any(grepl("least", count_published)), efs=first(efs), death=first(size[kind == "surface"]), method=paste(sort(unique(na.omit(method))), collapse="+"), conf=mean(conf, na.rm=TRUE), caveat=first(note), .groups="drop")
if (anyDuplicated(paste(new$el_id, new$mark, new$kind))) stop("a bone twice: ", paste(unique(new$el_id[duplicated(paste(new$el_id, new$mark, new$kind))]), collapse="; "))
# bones with a count and a size at death but no single marks: 0 = the authors say there are none; otherwise marks counted, not shown one by one (to be traced by a person)
NEWBORN <- c("IPS83152"=.04)                                                                     # kulan under three weeks: age known, no count
cs <- new %>% filter(el_id %in% b$el_id[b$n == 0], kind == "surface", !noscale, is.finite(size), grepl("[0-9]", count_published), !aged | individual %in% names(NEWBORN)) %>%
  mutate(lo=vapply(regmatches(count_published, gregexpr("[0-9]+", count_published)), function(v) min(num(v)), 0), hi=vapply(regmatches(count_published, gregexpr("[0-9]+", count_published)), function(v) max(num(v)), 0), least=grepl("least", count_published), born=individual %in% names(NEWBORN))
if (any(was <- paste(cs$individual, cs$element) %in% paste(els$individual, els$element))) { skip("step1_broad", paste(paste(cs$individual, cs$element)[was], collapse="; "), "count and size: bone is in the base version already"); cs <- cs[!was, ] }
b <- b %>% filter(n > 0); new <- new %>% filter(el_id %in% b$el_id)
b$pub[!is.finite(b$pub) | b$aged] <- NA; b$marks <- pmax(b$top, ifelse(is.na(b$pub), 0, b$pub))
# ---- the same bone in the base version ----
b$replaces <- NA_character_; was <- match(paste(b$individual, b$element), paste(els$individual, els$element)); drop <- integer(0)
for (i in which(!is.na(was))) for (j in which(els$individual == b$individual[i] & els$element == b$element[i])) {
  if (els$kind[j] == "ring") stop("ring series already there: ", els$el_id[j])
  if (els$species[j] != b$species[i]) stop("species differ: ", els$el_id[j])
  n0 <- els$count[j]; b$replaces[i] <- paste0(ifelse(is.na(b$replaces[i]), "", paste0(b$replaces[i], "; ")), els$dimension[j], " size ", els$size[j], ", count ", n0)
  if (is.na(b$pub[i]) && !is.na(n0)) b$marks[i] <- max(b$top[i], n0)
  if (is.na(els$size[j]) || els$dimension[j] == b$dimension[i]) drop <- c(drop, j) else if (!is.na(n0)) { els$count[j] <- NA; els$count_lo[j] <- NA; els$count_hi[j] <- NA; els$count_min[j] <- FALSE; els$note[j] <- paste0(ifelse(is.na(els$note[j]), "", paste0(els$note[j], "; ")), "count moved to the ring series") } }
if (length(drop)) els <- els[-drop, ]
b$replaces[b$el_id == MO] <- MO_OLD
els <- els %>% filter(kind == "ring" | !is.na(size) | !is.na(count))
stopifnot(!anyDuplicated(c(els$el_id, b$el_id)))
add_r <- new %>% left_join(b %>% select(el_id, marks), by="el_id") %>% transmute(species=taxon, individual, element, dimension, age0=ifelse(kind == "surface" & !(aged & !is.na(mark)), marks + .5, mark), size, source=b$source[match(el_id, b$el_id)], zone=ifelse(kind == "surface", "periosteal", "mark"), el_id,
  status=ifelse(!is.na(method) & method %in% c("printed", "G"), "published", "provisional"), method, confidence=conf) %>% filter(is.finite(size))
# sizes must rise with the number of the mark
bad <- add_r %>% arrange(el_id, age0) %>% group_by(el_id) %>% filter(any(diff(size) < -.005 * max(size))) %>% ungroup(); if (nrow(bad)) { print(as.data.frame(bad %>% select(el_id, age0, size))); stop("sizes do not rise with the mark number") }
add_e <- b %>% transmute(species, individual, element, dimension, source, efs=ifelse(is.na(efs), 2, unname(c(present=1, absent=0)[efs])), resorb=ifelse(key %in% RES0, 0, 1), kind="ring", size=NA_real_, count=ifelse(marks > top, marks, NA), count_min=atleast & marks > top, eroded=0, nrep=1, t_add=.5, size_logsd=0,
  note=caveat, el_id, eltype, count_lo=count, count_hi=ifelse(count_min, Inf, count), status="provisional"); add_e$efs[is.na(add_e$efs)] <- 2
add_c <- cs %>% transmute(species=taxon, individual, element, dimension, source, efs=unname(c(present=1, absent=0)[efs]), resorb=ifelse(born, 0, 1), kind="cs", size, count=ifelse(born, NA, (lo + hi) / 2), count_min=least & !born, eroded=0, nrep=1, t_add=ifelse(born, 0, .5), size_logsd=ifelse(grepl("good to about 15%", note), .14, 0),
  note, el_id, eltype, count_lo=ifelse(born, NA, lo), count_hi=ifelse(born, NA, ifelse(least, Inf, hi)), status="provisional"); add_c$efs[is.na(add_c$efs)] <- 2
# printed counts with printed sizes, nothing measured (images/step1_broad/counts_sizes.csv)
pc <- rd("images/step1_broad/counts_sizes.csv") %>% mutate(across(c(size, count_lo, count_hi), num), least=at_least %in% "yes", el_id=paste(specimen, element, dimension, sep=" | ")); stopifnot(!anyDuplicated(pc$el_id), !pc$el_id %in% c(els$el_id, b$el_id, cs$el_id))
add_c <- bind_rows(add_c, pc %>% transmute(species=taxon, individual=specimen, element, dimension, source=citation, efs=unname(c(present=1, absent=0)[efs]), resorb=1, kind="cs", size, count=(count_lo + count_hi) / 2, count_min=least, eroded=0, nrep=1, t_add=.5, size_logsd=0, note, el_id, eltype=firstword(element), count_lo, count_hi=ifelse(least, Inf, count_hi), status="published"))
add_c$efs[is.na(add_c$efs)] <- 2                                                                # no entry = not known
# ages and body lengths printed or plotted by the authors, no single marks (images/step1_broad/ages_sizes.csv); as the lizards of the base tables
ag <- rd("images/step1_broad/ages_sizes.csv") %>% mutate(across(c(size, age_yr, age_sd), num), el_id=paste(specimen, element, dimension, sep=" | "))
if ("noagama" %in% flags) { skip("El Mouden et al. 1999", "Agama impalearis", "left out (noagama)"); ag <- ag %>% filter(taxon != "Agama_impalearis") }
stopifnot(!anyDuplicated(ag$specimen), !ag$specimen %in% c(inds$individual, b$individual, add_c$individual))
add_c <- bind_rows(add_c, ag %>% transmute(species=taxon, individual=specimen, element, dimension, source=citation, efs=2, resorb=0, kind="cs", size, count=NA_real_, count_min=FALSE, eroded=0, nrep=1, t_add=.5, size_logsd=0, note, el_id, eltype="other", count_lo=NA_real_, count_hi=NA_real_, status="published"))
if ("nozero" %in% flags) { z <- add_c$count %in% 0; skip("step1_broad", paste(add_c$el_id[z], collapse="; "), "no growth marks (nozero)"); add_c <- add_c[!z, ] }
sex <- rep(NA_character_, nrow(b)); sex[grepl("\\bfemale\\b", b$caveat)] <- "female"; sex[is.na(sex) & grepl("\\bmale\\b", b$caveat)] <- "male"
add_i <- bind_rows(tibble(species=b$species, individual=b$individual, age_est=NA_real_, age_sd=NA_real_, sex=sex, status="provisional"), tibble(species=add_c$species, individual=add_c$individual, age_est=unname(NEWBORN[add_c$individual]), age_sd=ifelse(add_c$individual %in% names(NEWBORN), .03, NA), sex=NA_character_, status="provisional") %>%
  mutate(k=match(individual, ag$specimen), age_est=ifelse(is.na(k), age_est, ag$age_yr[k]), age_sd=ifelse(is.na(k), age_sd, ag$age_sd[k]), sex=ifelse(is.na(k), pc$sex[match(individual, pc$specimen)], ag$sex[k]), status=ifelse(is.na(k), status, "published"), k=NULL)) %>% distinct(individual, .keep_all=TRUE) %>% filter(!individual %in% inds$individual)
if (!"sex" %in% names(inds)) inds$sex <- NA_character_
inds$status <- "base"; rings <- bind_rows(rings, add_r[, intersect(names(rings), names(add_r))]); els <- bind_rows(els, add_e, add_c); inds <- bind_rows(inds, add_i)
stopifnot(!anyNA(els$efs), !anyNA(els$resorb), !anyDuplicated(inds$individual), !anyDuplicated(els$el_id), all(rings$el_id %in% els$el_id[els$kind == "ring"]), all(els$el_id[els$kind == "ring"] %in% rings$el_id), all(els$individual %in% inds$individual))

# ---- tree: the hand-assembled topology of 31_stage_broad.R with the new taxa (no branch lengths) ----
#  Anura: Pristimantis outside Physalaemus + Bufonidae (Oreophrynella outside Rhinella + Bufo).
#  Squamata: Lacertidae (Ophisops, Lacerta) sister to Iguania; Agamidae (Phrynocephalus + Agama, Pogona); Pleurodonta with Iguanidae
#   (Dipsosaurus outside; Sauromalus, Iguana, Cyclura, Amblyrhynchus + Conolophus: order not settled, drawn as one knot) and Phymaturus.
#  Turtles sister to Archosauria; the plesiosaur Kawanectes on the turtle line (CONTESTED: position of Sauropterygia).
#  Peirosauridae (Notosuchia) between Orthosuchus and Crocodylia. Cryolophosaurus between Coelophysis and Averostra (CONTESTED).
#  Raptorex next to Tyrannosaurus (CONTESTED: taken as a young tyrannosaurine). Dromiceiomimus with Rativates (Ornithomimidae).
#  Hyperodapedon (Rhynchosauria), then Proterochampsia, outside Archosauria; Sillosuchus and Saurosuchus on the crocodile line.
#  Herrerasauridae as first saurischians, Eodromaeus as first theropod, Eoraptor and Chromogisaurus as first sauropodomorphs (all CONTESTED).
#  Three unnamed sauropodomorphs of the Elliot Formation, one animal each (Toefy et al. 2025), on the line to Sauropoda in the order of their tree.
#  Phytosauria just outside Archosauria (CONTESTED). Europasaurus between Camarasaurus and Titanosauria. Psammodromus (Gallotiinae) outside the other
#  lacertids. Kokartus (stem salamander) next to Andrias. Exaeretodon (Traversodontidae) next to Diademodon.
#  Iguanodontidae indet. next to Hadrosauridae. Equus (Mammalia) next to Cynognathus + Diademodon.
#  Maniraptora: Similicaudipteryx + Caenagnathidae (Oviraptorosauria), Avimaia (Enantiornithes), Troodontidae + Tianyuraptor (CONTESTED).
orn   <- "(Jeholosaurus,(Orodromeus,((Psittacosaurus,Liaoceratops),(Tenontosaurus,(Dryosaurus,(Iguanodontidae,(Maiasaura,Hypacrosaurus)))))))"
sauro <- "(Eoraptor,(Chromogisaurus,((Plateosaurus,Massospondylus),(Sauropodiformes1551,(Sauropodiformes3314,(SauropodaK382,(Mamenchisaurus,(Northampton,(Janenschia,((Apatosaurus,Diplodocus),(Camarasaurus,(Europasaurus,(Alamosaurus,Rapetosaurus)))))))))))))"
mani  <- "((Similicaudipteryx,Caenagnathidae),(Avimaia,(Troodontidae,(Saurornitholestes,Tianyuraptor))))"
tet   <- sprintf("((Allosaurus,(Acrocanthosaurus,Meraxes)),(((Albertosaurus,Gorgosaurus),(Raptorex,Tyrannosaurus)),((Rativates,Dromiceiomimus),%s)))", mani)
thero <- sprintf("(Eodromaeus,((Syntarsus,Coelophysis),(Cryolophosaurus,(Ceratosaurus,%s))))", tet)
dino  <- sprintf("(%s,((Herrerasaurus,Sanjuansaurus),(%s,%s)))", orn, sauro, thero)
arch  <- sprintf("(Hyperodapedon,((Proterochampsa,Pseudochampsa),(Phytosauria,((Sillosuchus,(Saurosuchus,(Orthosuchus,(Peirosauridae,(Crocodylus,(Diplocynodon,(Alligator,Caiman))))))),(Asilisaurus,%s)))))", dino)
turt  <- "(Kawanectes,(Caretta,(Cuora,Stigmochelys)))"
squa  <- "((Psammodromus,(Ophisops,Lacerta)),((Phymaturus,(Dipsosaurus,(Sauromalus,Iguana,Cyclura,(Amblyrhynchus,Conolophus)))),((Phrynocephalus,Agama),Pogona)))"
saurop<- sprintf("(%s,(%s,%s))", squa, turt, arch)
thero_s <- "(Lycosuchus,((Scylacosauridae,Glanosuchus),(((Moschorhinus,Olivierosuchus),(Hofmeyria,Mirotenthes)),(Theriognathus,(Ictidosuchoides,(Tetracynodon,(Scaloposaurus,Microgomphodon)))))))"
gorg  <- sprintf("(Cyonosaurus,Gorgonops,Aelurognathus,Tigricephalus,Arctops,Inostrancevia%s)", paste0(",", sort(unique(gsub("_", "", inds$species[grepl("^Gorgonopsia_indet", inds$species)]))), collapse=""))   # unidentified animals: one tip each, order not known
synap <- sprintf("((Mycterosaurus,Varanops),(Lystrosaurus,(%s,(%s,((Cynognathus,(Diademodon,Exaeretodon)),Equus)))))", gorg, thero_s)
anura <- "(Pristimantis,(Physalaemus,(Oreophrynella,(Rhinella,Bufo))))"
full  <- read.tree(text=sprintf("(((Kokartus,Andrias),%s),(%s,%s));", anura, synap, saurop))
TIP <- c(Sauropodiformes_indet_NMQR_1551="Sauropodiformes1551", Sauropodiformes_indet_NMQR_3314="Sauropodiformes3314", "Sauropoda_indet_SAM-PK-K382"="SauropodaK382", Phytosauria_indet="Phytosauria", Peirosauridae_indet="Peirosauridae", Troodontidae_indet="Troodontidae", Iguanodontidae_indet="Iguanodontidae", Caenagnathidae_indet="Caenagnathidae", Scylacosauridae_indet="Scylacosauridae"); miss <- setdiff(unique(inds$species), tmap$species)
tmap <- bind_rows(tmap, tibble(species=miss, phylo_tip=ifelse(miss %in% names(TIP), TIP[miss], ifelse(grepl("^Gorgonopsia_indet", miss), gsub("_", "", miss), sub("_.*", "", miss))))) %>% filter(species %in% inds$species)
if (length(nt <- setdiff(tmap$phylo_tip, full$tip.label))) stop("no place in the tree for: ", paste(nt, collapse=", "))
if (!isTRUE(all.equal(keep.tip(full, tree0$tip.label), tree0, use.edge.length=FALSE))) stop("the tree of ", BASE, " is not contained in the new one")
tree <- keep.tip(full, unique(tmap$phylo_tip))

# ---- write ----
w <- function(x, f) write_csv(x, file.path(clean, paste0(PRE, "_", f))); w(rings, "rings.csv"); w(els, "elements.csv"); w(inds, "individuals.csv"); w(tmap, "species_to_tip.csv"); w(excl, "excluded.csv"); write.tree(tree, file.path(clean, paste0(PRE, "_tree.nwk")))
w(bind_rows(b %>% transmute(el_id, species, individual, element, dimension, source, holds="ring sizes", method, mean_confidence=round(conf, 2), marks_sized=n, marks_published=pub, at_least=atleast, size_at_death=death, in_base_before=replaces, checked_by="", caveat),
  add_c %>% transmute(el_id, species, individual, element, dimension, source, holds=ifelse(individual %in% c(ag$specimen, names(NEWBORN)), "age and size", "count and size"), marks_sized=0, marks_published=count, at_least=count_min, size_at_death=size, checked_by="", caveat=note)), "provenance.csv")
m <- rings %>% filter(zone == "mark"); cat(sprintf("%s = %s + provisional rings (confidence %g and up)\n  %-22s %6s %6s\n", PRE, BASE, MINC, "", BASE, PRE))
r0 <- rb("rings.csv"); if (!"zone" %in% names(r0)) r0$zone <- NA; r0 <- r0[is.na(r0$zone) | r0$zone == "mark", ]
for (q in list(c("species", n_distinct(rb("individuals.csv")$species), n_distinct(inds$species)), c("species with ring sizes", n_distinct(r0$species), n_distinct(m$species)), c("animals with ring sizes", n_distinct(r0$individual), n_distinct(m$individual)), c("bones with ring sizes", n_distinct(r0$el_id), n_distinct(m$el_id)), c("ring sizes", nrow(r0), nrow(m)), c("new: count and size only", 0, sum(!add_c$individual %in% ag$specimen)), c("new: age and size only", 0, nrow(ag)))) cat(sprintf("  %-24s %6s %6s\n", q[1], q[2], q[3]))
cat(sprintf("  new species: %d (%s)\n", length(miss), paste(sort(miss), collapse=", ")))
