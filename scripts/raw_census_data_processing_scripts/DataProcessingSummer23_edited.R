library(tidyverse)
library(googledrive)
library(janitor)
library(plotly)
library(ggplot2)
library(ggpubr)
library(ggthemes)

# Using URL of Cleaned Data folder in Shared Google Drive to access cleaned data files
ls_tibble <- drive_ls("https://drive.google.com/drive/u/0/folders/13oYwd-HibgA16vXYRtaZHhObD7vg1HxM");dim(ls_tibble)

for (file_id in ls_tibble$id) {
  drive_download(as_id(file_id), overwrite = TRUE)
}

# Don't need to update this, it just gives us column names
forColNames <- read_delim(file = "15052023cleaned.csv", delim = ",")[,c(2:7, 13:24)] 
colnames <- colnames(forColNames)

# Concatenating cleaned data files
data <- list()
for(i in 1:dim(ls_tibble)[1]){
  data[[i]] <- read_delim(ls_tibble$name[i], delim = ",") # reading in each data frame
  data[[i]] <- dplyr::select(data[[i]], colnames) # cutting out extraneous columns  
}

df <- plyr::ldply(data, data.frame);dim(df) # sticking the data frames together and checking dimension
df$Sub.Plot.Id <- as.numeric(df$Sub.Plot.Id) # making sure this is numeric

df <- df %>%
  mutate_if(is.character, str_trim) # cutting out extraneous white spaces in all columns of character class

df$Species.Name <- sub("^(.{4}).*", "\\1", df$Species.Name) 
# removing any weird addenda to species name code by selecting first four characters in Species.Name column 
# eg. ACRUí to ACRU

unique(df$Species.Name) # checking that the species codes look good

# Making sure R can read our azimuth readings by converting them to radians
# AND creating genus column (first two letters of species code)
df <- mutate(df,
             Angle = ifelse(450-as.numeric(Azimuth)<360, 450-as.numeric(Azimuth), 90-as.numeric(Azimuth)),
             Radians = Angle*(pi/180),
             Genus = str_extract(Species.Name, "[A-Z]{1,2}")
)


# Turning orientation + sub plot ID into row and column numbers
df$row <- c()
df$col <- c()

for(i in 1:dim(df)[1]){
  if(grepl("N", df$Orientation[i]) == "TRUE"){
    df$row[i] <- df$Sub.Plot.Id[i] %% 20
  } else if(grepl("S", df$Orientation[i]) == "TRUE"){
    df$row[i] <- (df$Sub.Plot.Id[i] %% 20 ) + 1
  } 
  if(grepl("W", df$Orientation[i]) == "TRUE"){
    df$col[i] <- floor(df$Sub.Plot.Id[i]/20) + 1
  } else if(grepl("E", df$Orientation[i])){
    df$col[i] <- floor(df$Sub.Plot.Id[i]/20)
  }
}

df$Stake <- paste(df$col, "-", df$row) # approximating stake number by pasting col + row number

# Converting azimuth + distance into x and y coordinates relative to the SW stake
xrel <- c()
yrel <- c()

for(i in 1:dim(df)[1]){
  if(df$Orientation[i] == "SW"){
    xrel[i] <- abs(df$`Distance..cm.`[i]*cos(df$Radians[i]))
    yrel[i] <- abs(df$`Distance..cm.`[i]*sin(df$Radians[i]))
  } else if(df$Orientation[i] == "NW"){
    xrel[i] <- abs(df$`Distance..cm.`[i]*cos(df$Radians[i]))
    yrel[i] <- 2000 - abs(df$`Distance..cm.`[i]*sin(df$Radians[i]))
  } else if(df$Orientation[i] == "SE"){
    xrel[i] <- 2000 - abs(df$`Distance..cm.`[i]*cos(df$Radians[i]))
    yrel[i] <- abs(df$`Distance..cm.`[i]*sin(df$Radians[i]))
  } else if(df$Orientation[i] == "NE"){
    xrel[i] <- 2000 - abs(df$`Distance..cm.`[i]*cos(df$Radians[i]))
    yrel[i] <- 2000 - abs(df$`Distance..cm.`[i]*sin(df$Radians[i]))
  }
}

df$xrel <- xrel
df$yrel <- yrel

# visualizing relative locations
ggplot(data = df) + geom_point(aes(color = Orientation, x = xrel, y = yrel))

# spreading locations across the site. Basically adding coordinates relative to 
# an SW stake to absolute coordinates of SW stakes 
df$ynew = ((as.numeric(df$`Sub.Plot.Id`)-1) %% 20)*2000+df$yrel 
df$xnew = df$xrel + as.numeric(df$`Sub.Plot.Id`)*100 - (as.numeric(df$`Sub.Plot.Id`) %% 20)*100

# visualizing "absolute" locations
ggplot(data = df, aes(x = xnew, y = ynew)) + 
  geom_point(aes(color = `Species.Name`, size = `DBH..cm.`)) + 
  theme_bw() + xlab("x (cm)") + ylab("y (cm)") + 
  scale_y_continuous(n.breaks = 20, limits = c(0, 40000), expand = c(0,0)) + 
  scale_x_continuous(n.breaks = 20, limits = c(0, 40000), expand = c(0,0)) +
  theme(legend.position = "none") + scale_size(range = c(0.03,2)) 

## 
# Adding binomial name
ls_tibble <- drive_ls("https://drive.google.com/drive/u/0/folders/1VOMxPgRP6FmqAfBEZ3mETMH0YLQ1WvzG");dim(ls_tibble)
for (file_id in ls_tibble$id) {
  drive_download(as_id(file_id), overwrite = TRUE)
}
species <- read.csv("ForestGeoSpeciesEd.csv", row.names = 1)
colnames(species)<- c("Species.Name", "Binomial")

df <- left_join(df, species);dim(df) # left join adds species name to 
                                     # relevant species code

##
# Adding in summer 22 data

ls_tibble <- drive_ls("https://drive.google.com/drive/u/0/folders/1sTif5socS6OT2uWz3SsxGLaNc24ecnua");dim(ls_tibble)

for (file_id in ls_tibble$id) {
  drive_download(as_id(file_id), overwrite = TRUE)
}

summer22Data <- read.csv("summer22Data.csv");dim(summer22Data)

##
# combining data frames
compare_df_cols(summer22Data, df, return = "mismatch")
df$Month <- as.integer(df$Month)
df$Azimuth <- as.integer(df$Azimuth)
df$Multi.Id <- as.integer(df$Multi.Id)

dfAll <- bind_rows(df, summer22Data);dim(dfAll)

# Plotting all
ggplot(data = dfAll, aes(x = xnew, y = ynew)) + 
  geom_point(aes(color = `Species.Name`, size = `DBH..cm.`)) + 
  theme_bw() + xlab("x (cm)") + ylab("y (cm)") + 
  scale_y_continuous(n.breaks = 20, limits = c(0, 40000), expand = c(0,0)) + 
  scale_x_continuous(n.breaks = 20, limits = c(0, 40000), expand = c(0,0)) +
  theme(legend.position = "none") + scale_size(range = c(0.03,2)) 

# Mini Plot (12 x 12)
map12 <- ggplot(data = subset(dfAll, xnew > 16000 &  ynew < 24000), aes(x = xnew, y = ynew)) + 
  geom_point(aes(color = Genus, text = paste0("Stand: ", Stand.,"\nYear: ", Year, "\nSpecies:",Species.Name,"\nTree: ", Tree.Id, "\nDist:", Distance..cm.), size = `DBH..cm.`)) +
  theme_bw() + xlab("x (cm)") + ylab("y (cm)") + 
  scale_y_continuous(n.breaks = 20, limits = c(0,24000), expand = c(0,0)) + 
  scale_x_continuous(n.breaks = 20, limits = c(16000,40000), expand = c(0,0)) +
  theme(legend.position = "none") + 
  scale_size(range = c(0.03,2)) 

p1 <- ggplotly(map12, tooltip = "text")
p1

# Writing all current compiled data to directory
write.csv(dfAll, "19052023compiled.csv") 
# can change the date here to iteratively update compiled map

# Then uploading csv to drive
drive_upload("19052023compiled.csv", path = as_id("1K1hRVvNKTmKrcb_JsW_hfH8tXra2_k0d"))

