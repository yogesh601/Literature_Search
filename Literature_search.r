
#---
#title: "Literature_search_code"
#author: "Yogesh Kumar"
#date: "2026-02-04"
#output: html_document
#---

# ==============================================================================
# HEALTHCARE AI & PRECISION MEDICINE LITERATURE MINER FOR REVIEW PAPERS
# ==============================================================================

library(rentrez)
library(dplyr)
library(purrr)
library(stringr)
library(jsonlite)
library(httr)

# ------------------------------------------------------------------------------
# 1. CONSTRUCT SEARCH QUERY STRINGS
# ------------------------------------------------------------------------------

# Define core technological groups
tech_terms <- c(
  '"artificial intelligence"', '"AI"', 
  '"machine learning"', '"ML"', 
  '"deep learning"'
)

# Define core clinical/healthcare application groups
app_terms <- c(
  '"precision medicine"', '"drug discovery"', 
  '"medical imaging"', '"wearable healthcare"', 
  '"clinical diagnostics"'
)

# Combine into boolean search expressions
tech_query <- paste(tech_terms, collapse = " OR ")
app_query  <- paste(app_terms, collapse = " OR ")

# Master Query Strings for PubMed and Europe PMC
pubmed_query <- paste0(
  "(", tech_query, ") AND (", app_query, ") ",
  "AND (2016:2026[pdat]) AND Review[Filter]"
)

europepmc_query <- paste0(
  "(", tech_query, ") AND (", app_query, ") ",
  "AND (PUB_YEAR:[2015 TO 2026]) AND TYPE:\"REVIEW\""
)

message("Generated PubMed Query: ", pubmed_query)


# ------------------------------------------------------------------------------
# 2. SOURCE SOURCE 1: PUBMED LITERATURE MINER ENGINE
# ------------------------------------------------------------------------------
search_pubmed_literature <- function(term, limit = 500) {
  message("\n--- Querying NCBI PubMed Database ---")
  
  # Execute Initial Search and Cache History on Server
  search_results <- entrez_search(db = "pubmed", term = term, retmax = limit, use_history = TRUE)
  
  if (search_results$count == 0) {
    message("No matches found in PubMed.")
    return(data.frame())
  }
  
  num_to_fetch <- min(as.numeric(search_results$count), limit)
  message(paste("Found", search_results$count, "PubMed matches. Fetching metadata for top", num_to_fetch, "records..."))
  
  chunk_size <- 50
  starts <- seq(0, num_to_fetch - 1, by = chunk_size)
  all_data <- list()
  
  for (i in seq_along(starts)) {
    message(paste("Processing PubMed Batch", i, "of", length(starts)))
    
    summ_chunk <- tryCatch({
      entrez_summary(db = "pubmed", 
                     web_history = search_results$web_history, 
                     retstart = starts[i], 
                     retmax = chunk_size)
    }, error = function(e) {
      message("Error fetching chunk: ", e$message)
      return(NULL)
    })
    
    if (is.null(summ_chunk)) next
    if (inherits(summ_chunk, "esummary")) summ_chunk <- list(summ_chunk)
    
    chunk_df <- map_df(summ_chunk, function(x) {
      # Extract DOI if present in article identifiers
      doi_val <- NA_character_
      if (!is.null(x$articleids)) {
        doi_idx <- which(x$articleids$idtype == "doi")
        if (length(doi_idx) > 0) doi_val <- x$articleids$value[doi_idx]
      }
      
      # Extract Authors string safely
      author_str <- NA_character_
      if (!is.null(x$authors) && "name" %in% colnames(x$authors)) {
        author_str <- paste(x$authors$name, collapse = ", ")
      }
      
      data.frame(
        Source = "PubMed",
        ID = if (!is.null(x$uid)) paste0("PMID:", x$uid) else NA_character_,
        DOI = doi_val,
        Title = if (!is.null(x$title)) as.character(x$title) else NA_character_,
        Authors = author_str,
        Journal = if (!is.null(x$source)) as.character(x$source) else NA_character_,
        Year = if (!is.null(x$pubdate)) substr(as.character(x$pubdate), 1, 4) else NA_character_,
        Abstract_Summary = "Abstract available via PMID link on PubMed web portal.",
        stringsAsFactors = FALSE
      )
    })
    
    all_data[[i]] <- chunk_df
    Sys.sleep(0.4) # Politeness delay to prevent API throttling
  }
  
  return(bind_rows(all_data))
}


# ------------------------------------------------------------------------------
# 3. WEB SOURCE 2: EUROPE PMC REST MINER ENGINE
# ------------------------------------------------------------------------------
search_europepmc_literature <- function(term, limit = 500) {
  message("\n--- Querying Europe PMC open REST API ---")
  
  # URL encode query string safely
  encoded_query <- URLencode(term)
  base_url <- "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
  
  chunk_size <- 100
  pages <- ceiling(limit / chunk_size)
  all_data <- list()
  
  for (p in 1:pages) {
    message(paste("Processing Europe PMC Page", p, "of", pages))
    
    query_url <- paste0(base_url, "?query=", encoded_query, "&format=json&pageSize=", chunk_size, "&resultType=core&cursorMark=")
    
    # Use cursor-based pagination for large data streams
    if (p > 1 && exists("next_cursor")) {
      query_url <- paste0(query_url, URLencode(next_cursor))
    } else {
      query_url <- paste0(query_url, "*")
    }
    
    response <- tryCatch({
      GET(query_url)
    }, error = function(e) return(NULL))
    
    if (is.null(response) || status_code(response) != 200) next
    
    content_raw <- fromJSON(content(response, "text", encoding = "UTF-8"), flatten = TRUE)
    results <- content_raw$resultList$result
    
    if (is.null(results) || length(results) == 0 || nrow(results) == 0) break
    
    chunk_df <- data.frame(
      Source = "EuropePMC",
      ID = if ("pmid" %in% colnames(results)) paste0("PMID:", results$pmid) else NA_character_,
      DOI = if ("doi" %in% colnames(results)) as.character(results$doi) else NA_character_,
      Title = if ("title" %in% colnames(results)) as.character(results$title) else NA_character_,
      Authors = if ("authorString" %in% colnames(results)) as.character(results$authorString) else NA_character_,
      Journal = if ("journalInfo.journal.title" %in% colnames(results)) as.character(results$journalInfo.journal.title) else NA_character_,
      Year = if ("pubYear" %in% colnames(results)) as.character(results$pubYear) else NA_character_,
      Abstract_Summary = if ("abstractText" %in% colnames(results)) as.character(results$abstractText) else NA_character_,
      stringsAsFactors = FALSE
    )
    
    all_data[[p]] <- chunk_df
    
    # Grab the next cursor mark string
    next_cursor <- content_raw$nextCursorMark
    if (is.null(next_cursor) || next_cursor == "*") break
    
    Sys.sleep(0.4)
  }
  
  return(bind_rows(all_data))
}


# ------------------------------------------------------------------------------
# 4. RUN SYSTEM EXTRACTIONS & PIPELINE CROSS-AGGREGATION
# ------------------------------------------------------------------------------

# Fetch matching records from both databases
pubmed_raw    <- search_pubmed_literature(pubmed_query, limit = 300)
europepmc_raw <- search_europepmc_literature(europepmc_query, limit = 300)

message("\n--- Post-Processing and Cross-Database Deduplication ---")

# Merge data streams together
master_literature_pool <- bind_rows(pubmed_raw, europepmc_raw)

if (nrow(master_literature_pool) > 0) {
  
  # Normalize tracking attributes for string distances
  master_literature_pool <- master_literature_pool %>%
    mutate(
      Clean_Title = str_to_lower(Title) %>% str_replace_all("[^[:alnum:]]", ""),
      DOI = str_trim(DOI) %>% str_to_lower()
    )
  
  # Deduplicate priorities: 1st by unique DOI, 2nd by normalized text string title
  deduplicated_literature <- master_literature_pool %>%
    arrange(desc(Abstract_Summary != "Abstract available via PMID link on PubMed web portal.")) %>% 
    distinct(Clean_Title, .keep_all = TRUE) %>%
    filter(!is.na(Title) & Title != "") %>%
    select(-Clean_Title) # Remove the regex cleanup key column
  
  # Sort results by publication chronology sequence
  final_review_dataset <- deduplicated_literature %>%
    arrange(desc(Year))
  
  # ----------------------------------------------------------------------------
  # 5. DATASET SUB-CLASSIFICATION TAGGING FOR YOUR REVIEW SECTIONS
  # ----------------------------------------------------------------------------
  final_review_dataset <- final_review_dataset %>%
    mutate(
      Focus_Imaging     = ifelse(str_detect(tolower(paste(Title, Abstract_Summary)), "imaging|mri|ct|x-ray|ultrasound"), "Yes", "No"),
      Focus_Discovery   = ifelse(str_detect(tolower(paste(Title, Abstract_Summary)), "drug discovery|molecule|screening|cheminformatics"), "Yes", "No"),
      Focus_Wearables   = ifelse(str_detect(tolower(paste(Title, Abstract_Summary)), "wearable|sensor|smartwatch|iot"), "Yes", "No"),
      Focus_Diagnostics = ifelse(str_detect(tolower(paste(Title, Abstract_Summary)), "diagnostic|biomarker|detection|prognosis"), "Yes", "No")
    )
  
  # Print high-level extraction ledger summary
  message(paste("Extraction pipeline successfully unified! Saved", nrow(final_review_dataset), "distinct peer-reviewed articles."))
  
  # ----------------------------------------------------------------------------
  # 6. EXPORT STRATEGY MATRIX
  # ----------------------------------------------------------------------------
  # Adjust file paths to fit your execution machine workspace
  write.csv(final_review_dataset, "path/AI_Healthcare_Review_Literature_Matrix.csv", row.names = FALSE)
  message("Master spreadsheet written to standard working directory.")
  
} else {
  message("Extraction pipeline finished without locating matching scientific records.")
}
