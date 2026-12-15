rsconnect::deployApp(appDir = ".", appName = "java-climate-mle",
  appFiles = c("global.R", "ui.R", "server.R", list.files("R", full.names = TRUE), "data/java_climate_clean.csv"),
  forceUpdate = TRUE)
