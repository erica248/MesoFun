library(googledrive)
library(readr)
library(dplyr)
library(stringr)

# Using URL of Raw Data folder in Shared Google Drive to access raw data files
ls_tibble <- drive_ls("https://drive.google.com/drive/u/0/folders/1V7TUqNu4VICP9lMLhbCNLbIvXeCW6-3x")

# Set today's date (dayMonthYear)
todaysDate <- "09062023"

todaysRawData <- ls_tibble[grepl(todaysDate, ls_tibble$name),]

# download all raw data files from the set date
for (file_id in todaysRawData$id) {
  drive_download(as_id(file_id), overwrite = TRUE)
}

# Set column names 
forColNames<- read_delim(file = "61NE_09062023_42656.csv", delim = ";")
cleanedColnames <- names(sapply(forColNames, class))

# Reading in raw data files
rawdata <- list()
for(i in 1:dim(todaysRawData)[1]){
  rawdata[[i]] <- read_delim(todaysRawData$name[i], delim = ";")
  colnames(rawdata[[i]]) <- cleanedColnames
}

rawdf <- plyr::ldply(rawdata, data.frame)

# Removing white space in Species.Name column, specifically
rawdf <- rawdf %>%
  mutate_if(is.character, str_trim)

#covert mm to cm
rawdf$DBH..cm. <- as.numeric(rawdf$DBH..cm.)/10

write_csv(file="09062023copy.csv", rawdf)
# This concatenated data file can be edited/cleaned, then saved to the cleaned data folder 

# All data from one day saved under date in cleaned data folder
drive_upload("09062023cleaned.csv", path = as_id("13oYwd-HibgA16vXYRtaZHhObD7vg1HxM"))

