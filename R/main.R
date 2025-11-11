#' DNA Sequence Encoding
#'
#' This function converts DNA sequences into positional nucleotide encoding.
#' It splits each DNA string into individual nucleotides and returns a data frame
#' with each nucleotide position as a factor variable.
#' @param dna_strings A character vector of DNA sequences.
#' @return A data frame where each column represents a nucleotide position.
#' @examples
#' dna_encoding(c("ATCG", "GCTA"))
#' @export
#' @importFrom stats predict
dna_encoding <- function(dna_strings){
  nn <- nchar( dna_strings[1] )
  seq_m <- matrix( unlist( strsplit(dna_strings, "") ), ncol = nn, byrow = TRUE)
  colnames(seq_m) <- paste0("nt_pos", 1:nn)
  seq_df <- as.data.frame(seq_m)
  seq_df[] <- lapply(seq_df, factor, levels = c("A", "T", "C", "G"))
  return(seq_df)
}

#' Multiple Samples Prediction for m6A Sites
#'
#' This function takes a data frame of multiple samples and uses a pre-trained machine learning model to predict m6A probabilities and status for all samples.
#' @param ml_fit A trained machine learning model (e.g., randomForest).
#' @param input_data A data frame containing feature values for multiple samples.
#' @param positive_threshold A numeric value between 0 and 1. Default is 0.5.
#' @return A data frame with original features plus two new columns.
#' @examples
#' model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
#' example_data <- read.csv(system.file("extdata", "m6A_input_example.csv", package = "m6APrediction"))
#' prediction_multiple(ml_fit = model, input_data = example_data, positive_threshold = 0.6)
#' @export
#' @import randomForest
#' @importFrom stats predict
prediction_multiple <- function(ml_fit, input_data, positive_threshold = 0.5){
  stopifnot(all(c("gc_content", "RNA_type", "RNA_region", "exon_length",
                  "distance_to_junction", "evolutionary_conservation", "DNA_5mer")
                %in% colnames(input_data)))
  input_data$RNA_type   <- factor(input_data$RNA_type,
                                  levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene"))
  input_data$RNA_region <- factor(input_data$RNA_region,
                                  levels = c("CDS", "intron", "3'UTR", "5'UTR"))
  seq_df <- dna_encoding(input_data$DNA_5mer)
  input_df <- cbind(input_data[, c("gc_content", "RNA_type", "RNA_region",
                                   "exon_length", "distance_to_junction",
                                   "evolutionary_conservation")],
                    seq_df)
  prob <- predict(ml_fit, newdata = input_df, type = "prob")[, "Positive"]
  status <- ifelse(prob > positive_threshold, "Positive", "Negative")

  input_data$predicted_m6A_prob <- prob
  input_data$predicted_m6A_status <- factor(status, levels = c("Negative", "Positive"))

  return(input_data)
}


#' Single Sample Prediction for m6A Sites
#'
#' This function takes individual feature values and uses a pre-trained machine learning model to predict the m6A probability and status for a single sample.
#' @param ml_fit A trained machine learning model (e.g., randomForest).
#' @param gc_content A numeric value for the GC content.
#' @param RNA_type A character string specifying the RNA type.
#' @param RNA_region A character string specifying the RNA region.
#' @param exon_length A numeric value for the length of exon.
#' @param distance_to_junction A numeric value for the distance to splice junction.
#' @param evolutionary_conservation A numeric value for evolutionary conservation score.
#' @param DNA_5mer A character string representing the DNA 5-mer sequence.
#' @param positive_threshold A numeric value between 0 and 1. Default is 0.5.
#' @return A named vector with two elements: "predicted_m6A_prob" and "predicted_m6A_status".
#' @examples
#' model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
#' prediction_single(ml_fit = model, gc_content = 0.6, RNA_type = "mRNA", RNA_region = "CDS",
#'     exon_length = 12, distance_to_junction = 5, evolutionary_conservation = 0.8,
#'     DNA_5mer = "ATCGAT", positive_threshold = 0.5)
#' @export
#' @import randomForest
prediction_single <- function(ml_fit, gc_content, RNA_type, RNA_region, exon_length, distance_to_junction, evolutionary_conservation, DNA_5mer, positive_threshold = 0.5){

  feature_df <- data.frame(
    gc_content, RNA_type, RNA_region, exon_length,
    distance_to_junction, evolutionary_conservation, DNA_5mer,
    stringsAsFactors = FALSE
  )

  feature_df$RNA_type   <- factor(feature_df$RNA_type,
                                  levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene"))
  feature_df$RNA_region <- factor(feature_df$RNA_region,
                                  levels = c("CDS", "intron", "3'UTR", "5'UTR"))

  seq_df <- dna_encoding(feature_df$DNA_5mer)
  seq_df[] <- lapply(seq_df, function(x) factor(x, levels = c("A","T","C","G")))

  input_df <- cbind(
    feature_df[, c("gc_content","RNA_type","RNA_region",
                   "exon_length","distance_to_junction","evolutionary_conservation")],
    seq_df
  )

  prob <- predict(ml_fit, newdata = input_df, type = "prob")[, "Positive"]
  status <- ifelse(prob > positive_threshold, "Positive", "Negative")

  returned_vector <- c("predicted_m6A_prob" = prob,
                       "predicted_m6A_status" = status)
  return(returned_vector)
}

system.file("extdata", "rf_fit.rds", package = "m6APrediction")
system.file("extdata", "m6A_input_example.csv", package = "m6APrediction")
