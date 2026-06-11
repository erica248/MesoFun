library(tidyverse)
library(googledrive)
library(janitor)


# Using URL of Cleaned Data folder in Shared Google Drive to access cleaned data files
ls_tibble <- drive_ls("https://drive.google.com/drive/u/0/folders/13oYwd-HibgA16vXYRtaZHhObD7vg1HxM");dim(ls_tibble)

for (file_id in ls_tibble$id) {
  drive_download(as_id(file_id), overwrite = TRUE)
}

forColTypes <- read_delim(file = "15052023cleaned.csv", delim = ",")[,c(1:6, 12:23)] 
colTypes <- as.vector(sapply(forColTypes, class))
cleanedColnames <- names(sapply(forColTypes, class))

# Concatenating cleaned data files
data <- list()
for(i in 1:dim(ls_tibble)[1]){
  data[[i]] <- read_delim(ls_tibble$name[i], delim = ",")[,c(1:6, 12:23)]
  colnames(data[[i]]) <- cleanedColnames
}

df <- plyr::ldply(data, data.frame)
df$Sub.Plot.Id <- as.numeric(df$Sub.Plot.Id) # making sure this is numeric
df$Species.Name <- gsub('[[:digit:]]+', '', df$Species.Name)


# convert azimuth to radians
# add col for orientation by extracting from the stand name
# add col for tree genus by extracting from species name
df <- mutate(df,
             Angle = ifelse(450-as.numeric(Azimuth)<360, 450-as.numeric(Azimuth), 90-as.numeric(Azimuth)),
             Radians = Angle*(pi/180),
             Genus = str_extract(Species.Name, "[A-Z]{1,2}")
)

df$row <- c()
df$col <- c()

# modulus to obtain row and column numbers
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

df$Stake <- paste(df$col, "-", df$row)

# Convert azimuth + distance into x and y coordinates relative to
# the SW stake, name xrel and yrel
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
# ggplot(data = df) + geom_point(aes(color = `Species.Name`, x = xrel, y = yrel))

# convert relative coordinates to absolute coordinates 
df$ynew = ((as.numeric(df$`Sub.Plot.Id`)-1) %% 20)*2000+df$yrel
df$xnew = df$xrel + as.numeric(df$`Sub.Plot.Id`)*100 - (as.numeric(df$`Sub.Plot.Id`) %% 20)*100

# visualize absolute locations
ggplot(data = df, aes(x = xnew, y = ynew)) + 
  geom_point(aes(color = `Species.Name`, size = `DBH..cm.`)) + 
  theme_bw() + xlab("x (cm)") + ylab("y (cm)") + 
  scale_y_continuous(n.breaks = 20, limits = c(0, 40000)) + 
  scale_x_continuous(n.breaks = 20, limits = c(0, 40000)) +
  theme(legend.position = "none") + scale_size(range = c(0.03,2))

## 
# Adding binomial name
ls_tibble <- drive_ls("https://drive.google.com/drive/u/0/folders/1VOMxPgRP6FmqAfBEZ3mETMH0YLQ1WvzG");dim(ls_tibble)
for (file_id in ls_tibble$id) {
  drive_download(as_id(file_id), overwrite = TRUE)
}
species <- read.csv("ForestGeoSpeciesEd.csv", row.names = 1)
colnames(species)<- c("Species.Name", "Binomial")

df <- left_join(df, species);dim(df)

#-------------------------Summer 22 data--------------

ls_tibble <- drive_ls("https://drive.google.com/drive/u/0/folders/1sTif5socS6OT2uWz3SsxGLaNc24ecnua");dim(ls_tibble)

for (file_id in ls_tibble$id) {
  drive_download(as_id(file_id), overwrite = TRUE)
}

summer22Data <- read.csv("summer22Data.csv");dim(summer22Data)

#----------------------Erica: looking for dates/tree ids-------------
view(summer22Data)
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
  scale_y_continuous(n.breaks = 20, limits = c(0, 40000)) + 
  scale_x_continuous(n.breaks = 20, limits = c(0, 40000)) +
  theme(legend.position = "none") + scale_size(range = c(0.03,2))




