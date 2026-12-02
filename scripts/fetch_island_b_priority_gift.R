#!/usr/bin/env Rscript
# Fixed public region only. No protected input, names, or island IDs in requests.
suppressPackageStartupMessages({library(GIFT);library(sf);library(jsonlite)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
out <- args[[1]];dir.create(out,recursive=TRUE,showWarnings=FALSE)
options(timeout=60)
v <- "3.2"
bbox <- cbind(c(-90,-59),c(9,25))
# Reuse the exact taxonomic and floristic conditions of the old acquisition.
x <- GIFT_checklists(taxon_name="Angiospermae",complete_taxon=TRUE,
    floristic_group="all",complete_floristic=FALSE,geo_type="Island",
    suit_geo=TRUE,coordinates=bbox,overlap="extent_intersect",
    remove_overlap=FALSE,namesmatched=TRUE,list_set_only=TRUE,GIFT_version=v)
m <- if(is.data.frame(x)) x else x$lists
stopifnot(is.data.frame(m),all(c("list_ID","entity_ID","entity_class","restricted","suit_geo","ref_ID","native_indicated","natural_indicated") %in% names(m)))
m <- m[!is.na(m$entity_class)&m$entity_class=="Island"&!is.na(m$restricted)&as.character(m$restricted)%in%c("0","FALSE","false")&!is.na(m$suit_geo)&as.character(m$suit_geo)%in%c("1","TRUE","true"),,drop=FALSE]
stopifnot(nrow(m)>0,length(unique(m$list_ID))<=300,length(unique(m$entity_ID))<=250)
# All eligible lists in the PUBLIC bounding box, not the selected target islands.
ids <- sort(unique(m$list_ID))
sh <- GIFT_shapes(entity_ID=sort(unique(m$entity_ID)),GIFT_version=v)
stopifnot(inherits(sh,"sf"),nrow(sh)>0,"entity_ID"%in%names(sh))
rows <- GIFT_checklists_raw(list_ID=ids,namesmatched=TRUE,taxon_name="Angiospermae",floristic_group="all",GIFT_version=v)
stopifnot(is.data.frame(rows),nrow(rows)>0,all(c("list_ID","native","naturalized","quest_native","questionable")%in%names(rows)))
stopifnot(all(as.character(rows$list_ID)%in%as.character(ids)))
refs <- GIFT_references(GIFT_version=v)
stopifnot(is.data.frame(refs),"ref_ID"%in%names(refs))
refs <- refs[as.character(refs$ref_ID)%in%as.character(m$ref_ID),,drop=FALSE]
write.csv(m,file.path(out,"metadata.csv"),row.names=FALSE,na="")
write.csv(rows,file.path(out,"checklists.csv"),row.names=FALSE,na="")
write.csv(refs,file.path(out,"references.csv"),row.names=FALSE,na="")
st_write(sh,file.path(out,"shapes.gpkg"),layer="gift_islands",delete_dsn=TRUE,quiet=TRUE)
write_json(list(gift_version=v,package_version=as.character(packageVersion("GIFT")),
  public_bbox=list(lon=c(-90,-59),lat=c(9,25)),list_rows=nrow(m),
  unique_lists=length(ids),unique_entities=length(unique(m$entity_ID)),
  shapes=nrow(sh),checklist_rows=nrow(rows),references=nrow(refs),
  retrieved_lists=length(unique(rows$list_ID)),restricted_access=FALSE),
  file.path(out,"manifest.json"),auto_unbox=TRUE,pretty=TRUE)
cat("Public regional GIFT acquisition complete. Raw source files remain in runner custody.\n")
