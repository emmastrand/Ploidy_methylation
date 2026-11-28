### Creating samplesheet for nextflow methylseq
### Holobiont Integration
### headers: sample,fastq_1,fastq_2,genome

## Load libraries 
library(dplyr)
library(stringr)
library(strex) 

### Read in sample sheet 

sample_list <- read.delim2("/work/pi_hputnam_uri_edu/estrand/HoloInt_WGBS/rawdata_file_list", header=F) %>% 
  dplyr::rename(fastq_1 = V1) %>%
  mutate(sample = str_after_nth(fastq_1, "WGBS/", 1),
         sample = str_before_nth(sample, "_S", 1),
         sample = paste0("HI_", sample)
         )

deduplicated_samples <- read.delim2("/scratch3/workspace/emma_strand_uri_edu-shared/HoloInt_all_deduplicated/deduplicated_bam_files.txt", header=F) %>%
  mutate(V1 = str_before_nth(V1, "\\.", 1))

raw_list <- sample_list %>% dplyr::select(sample) %>% distinct()
processed_list <- deduplicated_samples %>% dplyr::select(V1) %>% distinct()

setdiff(raw_list$sample, processed_list$V1)

raw_list %>%
  write.csv("/work/pi_hputnam_uri_edu/estrand/HoloInt_WGBS/sample_list.csv")

# creating sample ID 
sample_list$sample <- gsub("-", "_", sample_list$sample)

# keeping only rows with R1
sample_list <- filter(sample_list, grepl("R1", fastq_1, ignore.case = TRUE))

# duplicating column 
sample_list$fastq_2 <- sample_list$fastq_1

# replacing R1 with R2 in only one column 
sample_list$fastq_2 <- gsub("R1", "R2", sample_list$fastq_2)

# rearranging columns 
sample_list <- sample_list[,c(2,1,3)]

sample_list %>% write.csv("/work/pi_hputnam_uri_edu/estrand/HoloInt_WGBS/samplesheet.csv", 
                          row.names=FALSE, quote = FALSE)

sample_list %>% 
  subset(sample == "HI_1709") %>%
  write.csv("/work/pi_hputnam_uri_edu/estrand/HoloInt_WGBS/samplesheet1709.csv", 
                          row.names=FALSE, quote = FALSE)





