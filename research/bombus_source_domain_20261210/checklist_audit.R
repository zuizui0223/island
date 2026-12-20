# Audit species/country documentation only; no absence or native-state assignment.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
d <- readRDS(args[1])
ref <- read.csv(args[2], stringsAsFactors=FALSE)
stopifnot(is.data.frame(d), nrow(ref)==289L, length(unique(ref$normalized_species))==289L)
needed <- c("canonical","genus","taxon_rank","DiscoverLife_name","Alpha-3","official","Notes","matchCertainty","Source","canonical_withFlags")
stopifnot(all(needed %in% names(d)))
norm <- function(x) tolower(trimws(gsub("[[:space:]]+"," ",as.character(x))))
blank <- function(x) is.na(x) | trimws(as.character(x))==""
tab <- function(x) {
  y <- as.character(x)
  y[blank(y)] <- "(blank/NA)"
  sort(table(y),decreasing=TRUE)
}
cat("CHECKLIST_DIMENSIONS",nrow(d),ncol(d),"\n")
cat("CHECKLIST_FIELDS",paste(names(d),collapse="|"),"\n")
b <- as.data.frame(d[which(norm(d$genus)=="bombus" | grepl("^bombus ",norm(d$canonical))),,drop=FALSE])
b$tax <- norm(b$canonical)
b$exact <- b$tax %in% ref$normalized_species
b$country <- toupper(trimws(as.character(b[["Alpha-3"]])))
b$country_ok <- !is.na(b$country) & grepl("^[A-Z]{3}$",b$country)
b$rank <- norm(b$taxon_rank)
b$official_flag <- norm(b$official)
cat("BOMBUS_ROWS",nrow(b),"canonical_unique",length(unique(b$tax[!blank(b$tax)])),"\n")
cat("RANKS\n"); print(tab(b$rank))
cat("CERTAINTY\n"); print(tab(b$matchCertainty))
cat("OFFICIAL_FLAGS\n"); print(tab(b$official_flag))
cat("SOURCE_COUNTS\n"); print(head(tab(b$Source),25))
cat("NOTES_COUNTS\n"); print(head(tab(b$Notes),50))
cat("FLAGGED_NAME_DIFFERENCE",sum(!blank(b$canonical_withFlags)&norm(b$canonical_withFlags)!=b$tax,na.rm=TRUE),"\n")
status_fields <- grep("native|establish|introduc|origin|invas|alien|status",names(d),ignore.case=TRUE,value=TRUE)
cat("DEDICATED_STATUS_FIELD_CANDIDATES",paste(status_fields,collapse="|"),"\n")
# No silent trinomial-to-binomial conversion or uncertain-name adjudication.
s <- b[which(b$exact & b$rank=="species"),,drop=FALSE]
notes <- norm(s$Notes)
flags <- norm(s$canonical_withFlags)
s$note_candidate <- !blank(notes) & grepl("\\b(native|introduced|introduction|exotic|alien|naturalized|naturalised|non.native|invasive|adventive|established)\\b",notes,perl=TRUE)
s$flag_candidate <- !blank(flags) & grepl("\\b(native|introduced|introduction|exotic|alien|naturalized|naturalised|non.native|invasive|adventive|established)\\b",flags,perl=TRUE)
cat("EXACT_SPECIES_ROWS",nrow(s),"unique",length(unique(s$tax)),"\n")
cat("EXACT_SPECIES_NOTES",sum(!blank(s$Notes)),"notes_origin_word_rows",sum(s$note_candidate),"flag_origin_word_rows",sum(s$flag_candidate),"\n")
cat("ORIGIN_NOTE_CANDIDATES\n"); print(head(tab(s$Notes[s$note_candidate]),50))
cat("ORIGIN_FLAG_CANDIDATES\n"); print(head(tab(s$canonical_withFlags[s$flag_candidate]),30))
country <- s[which(s$country_ok),,drop=FALSE]
pairs <- unique(country[c("tax","country")])
official <- country[which(country$official_flag=="yes"),,drop=FALSE]
op <- unique(official[c("tax","country")])
m <- ref$normalized_species[as.logical(ref$exact_model_label)]
n <- length(unique(s$tax))
shared <- intersect(unique(s$tax),m)
new <- setdiff(unique(s$tax),m)
union <- union(unique(s$tax),m)
cat("COVERAGE",n,length(shared),length(new),length(union),"\n")
cat("COUNTRY_SUPPORT",nrow(country),nrow(pairs),length(unique(pairs$country)),nrow(op),length(unique(op$country)),"\n")
# Multiple notes per pair are not assumed conflicts without semantic review.
np <- unique(country[c("tax","country","Notes")])
note_mult <- table(paste(np$tax,np$country,sep="|"))
cat("MULTIPLE_NOTE_VALUES_PAIRS",sum(note_mult>1),"\n")
focus <- c("AUS","NZL","ZAF","JPN","USA","CAN","GBR","CHL","ARG","BRA","IND","CHN","IDN","MEX","CRI","ECU")
country_summary <- do.call(rbind,lapply(focus,function(k){
  q <- country[country$country==k,,drop=FALSE]
  data.frame(code=k,listed_exact_species=length(unique(q$tax)),official_listed_exact_species=length(unique(q$tax[which(q$official_flag=="yes")])),note_nonempty_rows=sum(!blank(q$Notes)),origin_note_candidate_rows=sum(q$note_candidate),origin_flag_candidate_rows=sum(q$flag_candidate))
}))
print(country_summary,row.names=FALSE)
out <- "checklist-audit"
dir.create(out,showWarnings=FALSE)
write.csv(country_summary,file.path(out,"COUNTRY_CONTEXT_COUNTS.csv"),row.names=FALSE)
# Only aggregate counts and non-sensitive accepted-name coverage flags.
coverage <- data.frame(reference_names=289,model_exact_names=length(m),checklist_exact_species_names=n,intersection=length(shared),checklist_only=length(new),union=length(union),country_pairs=nrow(pairs),countries=length(unique(pairs$country)),official_pairs=nrow(op),official_countries=length(unique(op$country)),country_rows=nrow(country),notes_origin_word_rows=sum(s$note_candidate),flag_origin_word_rows=sum(s$flag_candidate),dedicated_status_field_candidates=length(status_fields))
write.csv(coverage,file.path(out,"COVERAGE.csv"),row.names=FALSE)
cat("CHECKLIST_GATE_COMPLETE no_native_classification no_plant_fit\n")
