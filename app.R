library(shiny)
library(bslib)
library(dplyr)
library(plotly)
library(leaflet)
library(jsonlite)
library(forecast)

cities <- data.frame(
  city = c("Dhaka", "Chattogram", "Khulna", "Rajshahi", "Sylhet", "Barishal", "Rangpur", "Mymensingh"),
  lat  = c(23.81, 22.36, 22.85, 24.37, 24.89, 22.70, 25.74, 24.75),
  lon  = c(90.41, 91.78, 89.54, 88.60, 91.87, 90.37, 89.25, 90.41)
)
pollutants <- c("PM2.5" = "pm2_5", "PM10" = "pm10", "NO2" = "nitrogen_dioxide",
                "SO2" = "sulphur_dioxide", "O3" = "ozone", "CO" = "carbon_monoxide")
box_cols <- c("#ff2d95", "#ff6a00", "#7b2ff7", "#00b4d8", "#00c853", "#e91e8c")

# 24-hour limits in µg/m³ (check against the current gazette)
limits <- list(pm2_5 = c(WHO = 15, Bangladesh = 65),
               pm10  = c(WHO = 45, Bangladesh = 150))

aqi_labels <- c("Good", "Moderate", "Unhealthy for sensitive groups",
                "Unhealthy", "Very unhealthy", "Hazardous")
aqi_cols <- c("#00c853", "#ffc400", "#ff6d00", "#ff1744", "#aa00ff", "#880e4f")
aqi_i <- function(x) findInterval(x, c(0, 51, 101, 151, 201, 301))

# WHO 2021 24-hour guideline values (µg/m³); O3 is the 8-hour peak-season value
who <- c(pm2_5 = 15, pm10 = 45, nitrogen_dioxide = 25, sulphur_dioxide = 40,
         ozone = 100, carbon_monoxide = 4000)
adv_all  <- c("Air quality is good. Enjoy outdoor activities.",
              "Outdoor activity is fine for most people.",
              "Outdoor activity is fine for most people.",
              "Reduce long or heavy outdoor exertion.",
              "Avoid outdoor exertion.",
              "Stay indoors and avoid outdoor exertion.")
adv_sens <- c("No special precautions.",
              "Unusually sensitive people may notice coughing or irritation.",
              "Reduce long or heavy outdoor exertion and watch for coughing or shortness of breath.",
              "Limit outdoor time and keep medication at hand.",
              "Stay indoors and keep windows closed.",
              "Stay indoors, keep windows closed and seek medical advice if symptoms appear.")
tips <- c(
  pm2_5 = "fine particles reach deep into the lungs. Limit outdoor exertion; FFP2/N95 masks and air purifiers help.",
  pm10 = "on dusty days keep windows closed.",
  nitrogen_dioxide = "traffic is the main source. Avoid busy roads and rush hours; masks do not filter NO2.",
  sulphur_dioxide = "comes mainly from burning fuel. Avoid areas near industry.",
  ozone = "avoid strenuous outdoor activity in the afternoon.",
  carbon_monoxide = "comes from incomplete combustion. Avoid idling traffic and ventilate indoors.")

# column names expected in an uploaded station CSV
colmap <- c(pm2_5 = "PM25", pm10 = "PM10", nitrogen_dioxide = "NO2",
            sulphur_dioxide = "SO2", ozone = "O3", carbon_monoxide = "CO")

get_weather <- function(lat, lon) {
  fromJSON(paste0(
    "https://api.open-meteo.com/v1/forecast?latitude=", lat, "&longitude=", lon,
    "&current=temperature_2m,apparent_temperature,weather_code",
    "&daily=weather_code,temperature_2m_max,temperature_2m_min,precipitation_probability_max",
    "&timezone=Asia%2FDhaka&forecast_days=7"))
}
wx_icon <- function(code) {
  ifelse(code == 0, "\u2600\ufe0f", ifelse(code %in% 1:2, "\u26c5",
                                           ifelse(code == 3, "\u2601\ufe0f", ifelse(code %in% c(45, 48), "\U0001f32b\ufe0f",
                                                                                    ifelse(code %in% c(51:67, 80:82), "\U0001f327\ufe0f", ifelse(code %in% c(71:77, 85, 86), "\u2744\ufe0f",
                                                                                                                                                 ifelse(code >= 95, "\u26c8\ufe0f", "\u2601\ufe0f")))))))
}

get_air <- function(lat, lon) {
  url <- paste0(
    "https://air-quality-api.open-meteo.com/v1/air-quality?latitude=", lat,
    "&longitude=", lon,
    "&hourly=us_aqi,", paste(pollutants, collapse = ","),
    "&past_days=92&forecast_days=4&timezone=Asia%2FDhaka")
  d <- as.data.frame(fromJSON(url)$hourly)
  d$time <- as.POSIXct(d$time, format = "%Y-%m-%dT%H:%M", tz = "Asia/Dhaka")
  d
}

get_air_range <- function(lat, lon, start, end) {
  url <- paste0(
    "https://air-quality-api.open-meteo.com/v1/air-quality?latitude=", lat,
    "&longitude=", lon, "&hourly=", paste(pollutants, collapse = ","),
    "&start_date=", start, "&end_date=", end, "&timezone=Asia%2FDhaka")
  d <- as.data.frame(fromJSON(url)$hourly)
  d$time <- as.POSIXct(d$time, format = "%Y-%m-%dT%H:%M", tz = "Asia/Dhaka")
  d
}

# ---- Extreme Learning Machine (single hidden layer, random weights) ----
hr_feats <- function(t) {
  h <- as.integer(format(t, "%H"))
  c(sin(2 * pi * h / 24), cos(2 * pi * h / 24))
}
elm_fit <- function(y, times, lags = 24, nh = 100, lambda = 1, seed = 1) {
  set.seed(seed)
  mu <- mean(y); s <- sd(y); z <- (y - mu) / s; n <- length(z)
  X <- t(sapply((lags + 1):n, function(t) c(z[(t - lags):(t - 1)], hr_feats(times[t]))))
  Y <- z[(lags + 1):n]
  W <- matrix(runif(ncol(X) * nh, -1, 1), ncol(X), nh)
  b <- runif(nh, -1, 1)
  H <- 1 / (1 + exp(-(X %*% W + matrix(b, nrow(X), nh, byrow = TRUE))))
  beta <- solve(crossprod(H) + lambda * diag(nh), crossprod(H, Y))
  list(W = W, b = b, beta = beta, mu = mu, s = s, lags = lags, z = z)
}
elm_predict <- function(m, h, last_time) {
  z <- tail(m$z, m$lags); out <- numeric(h)
  for (i in seq_len(h)) {
    x <- matrix(c(z, hr_feats(last_time + i * 3600)), nrow = 1)
    p <- as.numeric((1 / (1 + exp(-(x %*% m$W + m$b)))) %*% m$beta)
    out[i] <- p; z <- c(z[-1], p)
  }
  pmax(out * m$s + m$mu, 0)
}
rmse <- function(a, f) sqrt(mean((a - f)^2))
mae  <- function(a, f) mean(abs(a - f))

# ---- One forecast graph per model ----
fc_panel <- function(r, key, name, col, ylab, ribbon = FALSE) {
  yr <- c(0, max(r$hist$y, r$arima, r$tbats, r$elm, r$ann, r$hi, na.rm = TRUE) * 1.1)
  p <- plot_ly() |>
    add_lines(x = r$hist$time, y = r$hist$y, name = "Observed",
              line = list(color = "#1f1147", width = 2))
  if (ribbon)
    p <- add_ribbons(p, x = r$ft, ymin = r$lo, ymax = r$hi, name = "95% interval",
                     fillcolor = "rgba(58,134,255,0.2)", line = list(color = "transparent"))
  p |>
    add_lines(x = r$ft, y = r[[key]], name = name, line = list(color = col, width = 3)) |>
    layout(xaxis = list(title = ""), yaxis = list(title = ylab, range = yr),
           paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
           font = list(family = "Poppins", color = "#2b1055"),
           legend = list(orientation = "h", y = 1.15))
}

# ---- Taylor diagram (plotly) ----
taylor_plot <- function(obs, preds) {
  so <- sd(obs)
  st <- sapply(preds, sd)
  rr <- sapply(preds, function(p) cor(obs, p))
  mx <- max(c(so, st)) * 1.2
  th <- seq(0, pi / 2, length.out = 100)
  grey <- list(color = "#cbb8ee", width = 1)
  p <- plot_ly()
  for (r in pretty(c(0, mx), 4)[-1]) if (r <= mx)
    p <- add_lines(p, x = r * cos(th), y = r * sin(th), showlegend = FALSE,
                   hoverinfo = "none", line = grey)
  cors <- c(0.2, 0.4, 0.6, 0.8, 0.9, 0.95, 0.99)
  for (cc in cors) {
    a <- acos(cc)
    p <- add_lines(p, x = c(0, mx * cos(a)), y = c(0, mx * sin(a)), showlegend = FALSE,
                   hoverinfo = "none", line = c(grey, dash = "dot"))
  }
  p <- add_text(p, x = 1.05 * mx * cos(acos(cors)), y = 1.05 * mx * sin(acos(cors)),
                text = cors, showlegend = FALSE, hoverinfo = "none")
  tt <- seq(0, pi, length.out = 200)
  for (k in pretty(c(0, so), 3)[-1]) {
    x <- so + k * cos(tt); y <- k * sin(tt)
    bad <- x < 0 | sqrt(x^2 + y^2) > mx
    p <- add_lines(p, x = ifelse(bad, NA, x), y = ifelse(bad, NA, y), showlegend = FALSE,
                   hoverinfo = "none", line = list(color = "#06a77d", width = 1, dash = "dash"))
  }
  p <- add_markers(p, x = so, y = 0, name = "Observed",
                   marker = list(symbol = "star", size = 18, color = "#00c853"))
  cols <- c("#3a86ff", "#ff9f1c", "#ff006e", "#8338ec")
  for (i in seq_along(preds)) {
    rc <- max(rr[i], 0)
    p <- add_markers(p, x = st[i] * rc, y = st[i] * sqrt(1 - rc^2), name = names(preds)[i],
                     marker = list(size = 15, color = cols[i], line = list(color = "white", width = 2)),
                     text = sprintf("%s<br>SD %.1f<br>r %.2f", names(preds)[i], st[i], rr[i]),
                     hoverinfo = "text")
  }
  layout(p, xaxis = list(title = "Standard deviation (µg/m³)", range = c(0, mx * 1.12)),
         yaxis = list(title = "Standard deviation (µg/m³)", range = c(0, mx * 1.12),
                      scaleanchor = "x"),
         paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
         font = list(family = "Poppins", color = "#2b1055"),
         legend = list(orientation = "h", y = -0.15))
}

# Common chart styling
style <- function(p, x = "", y = "") {
  layout(p, xaxis = list(title = x), yaxis = list(title = y),
         paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
         font = list(family = "Poppins", color = "#2b1055"),
         legend = list(orientation = "h", y = 1.12))
}

theme <- bs_theme(version = 5, bg = "#f4f0ff", fg = "#1b0f4a",
                  primary = "#7b2ff7", secondary = "#ff2d95", success = "#00c853",
                  info = "#00b4d8", warning = "#ff9f1c", danger = "#ff1744",
                  base_font = font_google("Poppins"),
                  heading_font = font_google("Poppins")) |>
  bs_add_rules("
    body { background: radial-gradient(circle at 10% 0%, #ffe3f4 0, transparent 40%),
                       radial-gradient(circle at 95% 10%, #d9f4ff 0, transparent 40%), #f4f0ff; }
    .navbar { background: linear-gradient(90deg,#6a11cb,#e91e8c 55%,#ff8a00) !important;
              box-shadow: 0 6px 24px rgba(106,17,203,.35); }
    .navbar-brand { font-weight: 800; font-size: 1.35rem; letter-spacing: .3px; }
    .navbar * { color: #fff !important; }
    .navbar .nav-link { border-radius: 999px; padding: 6px 16px !important; margin: 0 2px; font-weight: 600; transition: all .2s; }
    .navbar .nav-link:hover { background: rgba(255,255,255,.22); }
    .navbar .nav-link.active { background: rgba(255,255,255,.95) !important; color: #6a11cb !important; }
    .card { border: 0; border-radius: 18px; overflow: hidden; background: rgba(255,255,255,.92);
            box-shadow: 0 10px 30px rgba(106,17,203,.16); transition: transform .2s, box-shadow .2s; }
    .card:hover { transform: translateY(-3px); box-shadow: 0 16px 38px rgba(233,30,140,.25); }
    .card-header { background: linear-gradient(90deg,#00b4d8,#7b2ff7 60%,#e91e8c); color: #fff;
                   font-weight: 700; letter-spacing: .3px; border: 0; padding: 12px 18px; }
    .bslib-value-box { border-radius: 16px !important; box-shadow: 0 8px 20px rgba(0,0,0,.18); }
    .bslib-sidebar-layout > .sidebar { background: linear-gradient(180deg,#efe3ff,#ffe3f4); }
    .btn-primary { background: linear-gradient(90deg,#7b2ff7,#e91e8c); border: 0; border-radius: 999px;
                   font-weight: 700; padding: 10px 22px; box-shadow: 0 6px 16px rgba(233,30,140,.4); }
    .btn-primary:hover { transform: translateY(-2px); filter: brightness(1.08); }
    .btn-default, .btn-success { border-radius: 999px; }
    .hero { position: relative; overflow: hidden; box-shadow: 0 14px 34px rgba(0,0,0,.25); }
    .hero::after { content: ''; position: absolute; right: -60px; top: -60px; width: 240px; height: 240px;
                   border-radius: 50%; background: rgba(255,255,255,.18); }
    .hero::before { content: ''; position: absolute; right: 80px; bottom: -90px; width: 200px; height: 200px;
                    border-radius: 50%; background: rgba(255,255,255,.12); }
    .daycard { transition: transform .2s; box-shadow: 0 6px 16px rgba(106,17,203,.15); }
    .daycard:hover { transform: translateY(-4px); }
    .form-select, .form-control { border-radius: 12px; border: 2px solid #e2d4ff; }
    .footerbar { background: linear-gradient(90deg,#6a11cb,#e91e8c,#ff8a00); color: #fff; }
  ")

ui <- page_navbar(
  title = "\U0001f32c\ufe0f Dhaka Air Quality",
  theme = theme,
  fillable = FALSE,
  footer = div(class = "footerbar", style = "text-align:center;padding:16px;font-size:13px;margin-top:20px;",
               "Developed by ", tags$b("Mustafizur Rahman"),
               ", Quality, Environment, Health and Safety (QEHS), United Engineering and Power Services Limited (UEPSL), United Group."),
  sidebar = sidebar(
    selectInput("pol", "Pollutant", pollutants),
    sliderInput("days", "Past days to show", 7, 92, 30),
    downloadButton("dl", "Download hourly data"),
    helpText("Source: Open-Meteo (CAMS model estimates, not ground monitor readings).")
  ),
  nav_panel("Today",
            uiOutput("today"),
            card(card_header("Pollutants vs WHO 24-hour guideline (last 24 h)"), uiOutput("boxes"),
                 helpText("Green = within WHO guideline, orange = above, red = more than 2 times above.")),
            card(card_header("Next 3 days"), uiOutput("days3")),
            card(card_header("Tomorrow's pollutant forecast"), uiOutput("tmr")),
            card(card_header("Weather, next 7 days"), uiOutput("weather")),
            card(card_header("What should I do?"), uiOutput("advice")),
            card(card_header("Hourly AQI forecast"), plotlyOutput("fc"))),
  nav_panel("Trend",
            card(card_header("Daily mean concentration"), plotlyOutput("trend", height = 450))),
  nav_panel("Patterns",
            card(card_header("Hour by day heatmap"),
                 layout_columns(
                   selectInput("heatpal", "Colour palette",
                               c("Air quality", "Fire", "Ocean", "Rainbow")),
                   selectInput("heatori", "Layout",
                               c("Hours across, days down", "Days across, hours down")),
                   col_widths = c(6, 6)),
                 plotlyOutput("heat", height = 520)),
            card(card_header("Average by hour of day"), plotlyOutput("diurnal"))),
  nav_panel("Forecast models",
            card(card_header("Forecast settings"),
                 layout_columns(
                   selectInput("h", "Forecast horizon (hours)", c(24, 48, 72), 72),
                   actionButton("run", "Run ARIMA, TBATS, ELM and ANN", class = "btn-primary"),
                   col_widths = c(6, 6)),
                 helpText("Uses the selected pollutant and the past-days window in the sidebar (use 30 or more days for better fits). Models are tested on the last block of hours before forecasting ahead. TBATS is the slowest and may take a minute.")),
            layout_columns(
              card(card_header("ARIMA forecast"), plotlyOutput("fc_arima", height = 320)),
              card(card_header("TBATS forecast"), plotlyOutput("fc_tbats", height = 320)),
              card(card_header("ELM forecast"),   plotlyOutput("fc_elm",   height = 320)),
              card(card_header("ANN forecast"),   plotlyOutput("fc_ann",   height = 320)),
              col_widths = c(6, 6, 6, 6)),
            layout_columns(
              card(card_header("Taylor diagram (validation on held-out hours)"),
                   plotlyOutput("taylor", height = 480)),
              card(card_header("Validation statistics"), tableOutput("metrics"),
                   helpText("Taylor diagram: the green star is the observed data and the closer a model sits to it, the better. Distance from the origin is standard deviation, angle is correlation, and distance to the star is centred RMSD.")),
              col_widths = c(7, 5))),
  nav_panel("Map",
            card(height = 620, full_screen = TRUE,
                 card_header("Current US AQI by city"), leafletOutput("map", height = "100%"))),
  nav_panel("Data and models",
            card(card_header("Station data (Department of Environment monitors)"),
                 fileInput("csv", "CSV with columns date, PM10, PM25, SO2, CO, NO2, O3 (daily means, µg/m³)",
                           accept = ".csv"),
                 helpText("If station_daily.csv is in the app folder it is used automatically, with no upload. You can also upload your own CSV to compare for your view only. Station data are compared with CAMS estimates for the same dates.")),
            card(card_header("Station vs CAMS (daily means, selected pollutant)"),
                 plotlyOutput("cmp", height = 380)),
            card(card_header("Agreement between station and CAMS"), tableOutput("cmptab"),
                 helpText("Bias = CAMS minus station. R² is for daily values.")),
            card(card_header("Models and accuracy"),
                 helpText("Run the models first on the Forecast models tab. Accuracy is from the held-out hours of that run (selected pollutant)."),
                 tableOutput("modeltab"))),
  nav_panel("About",
            layout_columns(
              card(card_header("Developed by"),
                   h4("Mustafizur Rahman"),
                   p("Quality, Environment, Health and Safety (QEHS)"),
                   p("United Engineering and Power Services Limited (UEPSL)"),
                   p("United Group, Dhaka, Bangladesh")),
              card(card_header("What this app shows"),
                   tags$ul(
                     tags$li("Today's air quality in Dhaka and the next 3 days"),
                     tags$li("Pollutants compared with WHO 24-hour guideline values"),
                     tags$li("Health advice for each air-quality level"),
                     tags$li("Current weather with a 7-day outlook"),
                     tags$li("Trends, hour-by-day patterns, a map of 8 Bangladesh cities and hourly data download"))),
              col_widths = c(5, 7)),
            layout_columns(
              card(card_header("Models"),
                   p("Four forecasting models are fitted on the hourly series of the selected pollutant: ARIMA, TBATS, ELM (extreme learning machine) and ANN (artificial neural network)."),
                   p("Each model is tested on held-out hours and compared by RMSE, MAE, R² and a Taylor diagram, so the best model can be chosen for each pollutant.")),
              card(card_header("Data"),
                   tags$ul(
                     tags$li("Air quality: CAMS global atmospheric model estimates via Open-Meteo (not ground monitor readings)"),
                     tags$li("Weather: Open-Meteo"),
                     tags$li("Station check: Department of Environment CAMS-BD measurements (Mendeley Data, Daffodil International University), when station_daily.csv is provided"),
                     tags$li("Updated every hour"))),
              col_widths = c(6, 6)),
            card(card_header("Accuracy and limits"),
                 p("CAMS estimates are model values on a coarse grid (tens of kilometres), so they describe the general level of air quality across Dhaka, not individual neighbourhoods. Accuracy of each forecast model is shown on the Forecast models tab and varies by pollutant and period. Forecasts beyond the first day are less certain."),
                 p(style = "color:#a33;", "Research tool. It is not an official warning or medical advice. Use official Department of Environment data for regulatory purposes."),
                 p(style = "font-size:12px;color:#666;",
                   "Data sources: Open-Meteo (CC BY 4.0). Contains modified Copernicus Atmosphere Monitoring Service (CAMS) information.")))
)

server <- function(input, output, session) {
  
  all_data <- reactive({
    invalidateLater(3600 * 1000)
    out <- tryCatch(Map(get_air, cities$lat, cities$lon), error = function(e) NULL)
    shiny::validate(shiny::need(out, "Could not load data. Check your internet connection and reload."))
    setNames(out, cities$city)
  })
  
  dhaka <- reactive(all_data()[["Dhaka"]])
  past  <- reactive(filter(dhaka(), time <= Sys.time(),
                           time >= Sys.time() - input$days * 86400))
  latest <- function(d) tail(filter(d, time <= Sys.time(), !is.na(us_aqi)), 1)
  ylab <- reactive(paste(names(pollutants)[pollutants == input$pol], "(µg/m³)"))
  
  output$gauge <- renderPlotly({
    x <- latest(dhaka())
    ends <- c(0, 50, 100, 150, 200, 300, 500)
    plot_ly(type = "indicator", mode = "gauge+number", value = x$us_aqi,
            title = list(text = aqi_labels[aqi_i(x$us_aqi)]),
            gauge = list(
              axis = list(range = list(0, 500)),
              bar = list(color = "#1f1147", thickness = 0.25),
              steps = lapply(1:6, function(i)
                list(range = c(ends[i], ends[i + 1]), color = aqi_cols[i])))) |>
      layout(margin = list(l = 30, r = 30), paper_bgcolor = "rgba(0,0,0,0)")
  })
  
  wx <- reactive({
    invalidateLater(3600 * 1000)
    tryCatch(get_weather(23.81, 90.41), error = function(e) NULL)
  })
  
  day_mean <- function(offset) {
    tz <- "Asia/Dhaka"; d <- dhaka()
    d <- if (offset == 0) filter(d, time <= Sys.time(), time > Sys.time() - 86400)
    else filter(d, as.Date(time, tz = tz) == as.Date(Sys.time(), tz = tz) + offset)
    colMeans(d[, c("us_aqi", unname(pollutants))], na.rm = TRUE)
  }
  who_col <- function(v, lim) if (v <= lim) "#06a77d" else if (v <= 2 * lim) "#ff9f1c" else "#ff1744"
  poll_boxes <- function(m) {
    layout_column_wrap(width = "150px",
                       !!!lapply(seq_along(pollutants), function(i) {
                         code <- pollutants[[i]]
                         value_box(names(pollutants)[i], round(m[[code]], 1),
                                   paste("µg/m³ · WHO", who[[code]]),
                                   theme = value_box_theme(bg = who_col(m[[code]], who[[code]]), fg = "#ffffff"))
                       }))
  }
  
  output$today <- renderUI({
    x <- latest(dhaka()); i <- aqi_i(x$us_aqi); w <- wx()
    wtxt <- if (is.null(w)) "" else sprintf(
      "%s %.0f °C · feels like %.0f °C · %.0f° / %.0f° · rain chance %s%%",
      wx_icon(w$current$weather_code), w$current$temperature_2m,
      w$current$apparent_temperature, w$daily$temperature_2m_min[1],
      w$daily$temperature_2m_max[1], w$daily$precipitation_probability_max[1])
    div(class = "hero", style = paste0("background:linear-gradient(135deg,", aqi_cols[i], ",", aqi_cols[i], "dd);color:white;padding:28px;border-radius:20px;margin-bottom:18px;"),
        div(format(Sys.time(), "Today · %a %d %b · Dhaka", tz = "Asia/Dhaka")),
        div(style = "font-size:68px;font-weight:700;line-height:1.1", round(x$us_aqi)),
        h4(aqi_labels[i]), div(adv_all[i]),
        div(style = "margin-top:10px;font-size:18px", wtxt))
  })
  
  output$boxes <- renderUI(poll_boxes(day_mean(0)))
  
  output$days3 <- renderUI({
    w <- wx()
    layout_column_wrap(width = "180px", !!!lapply(1:3, function(o) {
      m <- day_mean(o); i <- aqi_i(m[["us_aqi"]])
      tgt <- as.Date(Sys.time(), tz = "Asia/Dhaka") + o
      wl <- if (is.null(w)) "" else sprintf("%s %.0f° / %.0f° · rain %s%%",
                                            wx_icon(w$daily$weather_code[o + 1]), w$daily$temperature_2m_min[o + 1],
                                            w$daily$temperature_2m_max[o + 1], w$daily$precipitation_probability_max[o + 1])
      div(class = "daycard", style = paste0("border-top:8px solid ", aqi_cols[i], ";padding:12px 16px;background:#fff;border-radius:14px;"),
          tags$b(format(tgt, "%a %d %b")),
          div(style = "font-size:34px;font-weight:700", round(m[["us_aqi"]])),
          div(aqi_labels[i]), div(wl))
    }))
  })
  
  output$tmr <- renderUI({
    m <- day_mean(1)
    tagList(div(style = "margin-bottom:8px;", tags$b(format(as.Date(Sys.time(), tz = "Asia/Dhaka") + 1, "%a %d %b")),
                paste0(" · AQI ", round(m[["us_aqi"]]), " · ", aqi_labels[aqi_i(m[["us_aqi"]])])),
            poll_boxes(m))
  })
  
  output$weather <- renderUI({
    w <- wx()
    shiny::validate(shiny::need(!is.null(w), "Weather data could not be loaded."))
    layout_column_wrap(width = "110px", !!!lapply(1:7, function(k)
      div(class = "daycard", style = "text-align:center;padding:10px;background:linear-gradient(180deg,#fff,#f3e9ff);border-radius:14px;",
          tags$b(format(as.Date(w$daily$time[k]), "%a %d")),
          div(style = "font-size:28px", wx_icon(w$daily$weather_code[k])),
          div(sprintf("%.0f° / %.0f°", w$daily$temperature_2m_max[k], w$daily$temperature_2m_min[k])),
          div(sprintf("rain %s%%", w$daily$precipitation_probability_max[k])))))
  })
  
  output$advice <- renderUI({
    m <- day_mean(0); i <- aqi_i(m[["us_aqi"]]); t1 <- day_mean(1)
    over <- pollutants[sapply(pollutants, function(c) m[[c]] > who[[c]])]
    tagList(tags$ul(
      tags$li(tags$b("Everyone: "), adv_all[i]),
      tags$li(tags$b("Sensitive groups: "), adv_sens[i],
              " (people with asthma or lung or heart disease, children, older adults, pregnant women, outdoor workers)."),
      lapply(over, function(c) tags$li(sprintf("%s %.1f µg/m³ is above the WHO 24-h guideline (%s): %s",
                                               names(pollutants)[pollutants == c], m[[c]], who[[c]], tips[[c]]))),
      tags$li(tags$b("Tomorrow: "), aqi_labels[aqi_i(t1[["us_aqi"]])], " (", round(t1[["us_aqi"]]), ") · ",
              adv_all[aqi_i(t1[["us_aqi"]])])),
      p(style = "color:#a33;", "Model-based estimate, not an official warning or medical advice."))
  })
  
  output$fc <- renderPlotly({
    d <- filter(dhaka(), time > Sys.time(), !is.na(us_aqi))
    plot_ly(d, x = ~time, y = ~us_aqi, type = "scatter", mode = "lines+markers",
            line = list(color = "#8338ec", width = 3, shape = "spline"),
            marker = list(color = aqi_cols[aqi_i(d$us_aqi)], size = 7),
            fill = "tozeroy", fillcolor = "rgba(241,7,163,0.15)") |>
      style(y = "US AQI")
  })
  
  output$trend <- renderPlotly({
    d <- past() |>
      group_by(date = as.Date(time, tz = "Asia/Dhaka")) |>
      summarise(value = mean(.data[[input$pol]], na.rm = TRUE))
    p <- plot_ly(d, x = ~date, y = ~value, type = "bar", name = "Daily mean",
                 marker = list(color = d$value, colorscale = "Portland"))
    lim <- limits[[input$pol]]
    for (n in names(lim)) {
      p <- add_trace(p, x = d$date, y = rep(lim[[n]], nrow(d)), inherit = FALSE,
                     type = "scatter", mode = "lines", name = paste(n, "24 h limit"),
                     line = list(dash = "dash", width = 3,
                                 color = if (n == "WHO") "#00c853" else "#ff1744"))
    }
    style(p, y = ylab())
  })
  
  output$heat <- renderPlotly({
    d <- past() |>
      mutate(date = as.Date(time, tz = "Asia/Dhaka"),
             hour = as.integer(format(time, "%H")))
    z <- tapply(d[[input$pol]], list(d$date, d$hour), mean)
    dates <- as.Date(rownames(z)); hrs <- as.integer(colnames(z))
    pal <- switch(input$heatpal,
                  "Air quality" = list(list(0, "#00c853"), list(0.25, "#ffc400"), list(0.5, "#ff6d00"),
                                       list(0.75, "#ff1744"), list(1, "#880e4f")),
                  "Fire" = "YlOrRd", "Ocean" = "YlGnBu", "Rainbow" = "Jet")
    tip <- paste0("%{x}<br>%{y}<br>", ylab(), ": %{z:.1f}<extra></extra>")
    if (input$heatori == "Days across, hours down") {
      p <- plot_ly(x = dates, y = hrs, z = t(z), type = "heatmap", colorscale = pal,
                   xgap = 1, ygap = 1, hovertemplate = tip, colorbar = list(title = ylab()))
      style(p, y = "Hour (Dhaka time)")
    } else {
      p <- plot_ly(x = hrs, y = dates, z = z, type = "heatmap", colorscale = pal,
                   xgap = 1, ygap = 1, hovertemplate = tip, colorbar = list(title = ylab()))
      style(p, x = "Hour (Dhaka time)")
    }
  })
  
  output$diurnal <- renderPlotly({
    d <- past() |>
      group_by(hour = as.integer(format(time, "%H"))) |>
      summarise(value = mean(.data[[input$pol]], na.rm = TRUE))
    plot_ly(d, x = ~hour, y = ~value, type = "bar",
            marker = list(color = d$value, colorscale = "Portland")) |>
      style(x = "Hour (Dhaka time)", y = ylab())
  })
  
  output$map <- renderLeaflet({
    aqi <- sapply(all_data(), function(d) latest(d)$us_aqi)
    aqi[is.na(aqi)] <- 0
    leaflet(cities) |>
      addTiles() |>
      addCircleMarkers(~lon, ~lat, radius = 18, color = "white", weight = 3,
                       fillColor = aqi_cols[aqi_i(aqi)], fillOpacity = 0.95,
                       label = paste0(cities$city, ": AQI ", round(aqi))) |>
      addLegend("bottomright", colors = aqi_cols, labels = aqi_labels, title = "US AQI")
  })
  
  fres <- eventReactive(input$run, {
    d <- past() |> filter(!is.na(.data[[input$pol]]))
    y <- d[[input$pol]]; tm <- d$time; n <- length(y); h <- as.integer(input$h)
    shiny::validate(shiny::need(n > 24 * 5 + h, "Not enough data: increase past days in the sidebar."))
    withProgress(message = "Fitting ARIMA, TBATS and ELM...", {
      arima_fit <- function(v) auto.arima(ts(v, frequency = 24), max.p = 3, max.q = 3,
                                          max.P = 1, max.Q = 1, approximation = TRUE)
      tbats_fit <- function(v) tbats(ts(v, frequency = 24), seasonal.periods = 24,
                                     use.box.cox = FALSE, use.trend = FALSE,
                                     use.parallel = FALSE)
      ann_fit <- function(v) { set.seed(1)
        nnetar(ts(v, frequency = 24), p = 24, P = 1, size = 10, repeats = 10) }
      tr <- 1:(n - h); te <- (n - h + 1):n
      incProgress(0.1)
      ho <- list(ARIMA = as.numeric(forecast(arima_fit(y[tr]), h = h)$mean))
      incProgress(0.15)
      ho$TBATS <- as.numeric(forecast(tbats_fit(y[tr]), h = h)$mean)
      incProgress(0.25)
      ho$ELM <- elm_predict(elm_fit(y[tr], tm[tr]), h, tm[n - h])
      ho$ANN <- as.numeric(forecast(ann_fit(y[tr]), h = h)$mean)
      ho <- lapply(ho, function(v) pmax(v, 0))
      af <- forecast(arima_fit(y), h = h, level = 95)
      incProgress(0.15)
      tf <- forecast(tbats_fit(y), h = h)
      incProgress(0.25)
      ef <- elm_predict(elm_fit(y, tm), h, tm[n])
      nf <- forecast(ann_fit(y), h = h)
      incProgress(0.1)
    })
    obs <- y[te]
    list(hist = tail(data.frame(time = tm, y = y), 24 * 7),
         ft = tm[n] + (1:h) * 3600,
         arima = pmax(as.numeric(af$mean), 0),
         lo = pmax(as.numeric(af$lower), 0), hi = as.numeric(af$upper),
         tbats = pmax(as.numeric(tf$mean), 0), elm = ef,
         ann = pmax(as.numeric(nf$mean), 0),
         obs = obs, ho = ho,
         met = data.frame(Model = names(ho),
                          RMSE = sapply(ho, function(p) rmse(obs, p)),
                          MAE  = sapply(ho, function(p) mae(obs, p)),
                          r    = sapply(ho, function(p) cor(obs, p)),
                          SD   = sapply(ho, sd),
                          row.names = NULL))
  })
  
  output$fc_arima <- renderPlotly(fc_panel(fres(), "arima", "ARIMA", "#3a86ff", ylab(), ribbon = TRUE))
  output$fc_tbats <- renderPlotly(fc_panel(fres(), "tbats", "TBATS", "#ff9f1c", ylab()))
  output$fc_elm   <- renderPlotly(fc_panel(fres(), "elm",   "ELM",   "#ff006e", ylab()))
  output$fc_ann   <- renderPlotly(fc_panel(fres(), "ann",   "ANN",   "#8338ec", ylab()))
  
  output$taylor <- renderPlotly({
    r <- fres()
    taylor_plot(r$obs, r$ho)
  })
  
  output$metrics <- renderTable(fres()$met, digits = 2)
  
  station <- reactive({
    path <- if (!is.null(input$csv)) input$csv$datapath else "station_daily.csv"
    shiny::validate(shiny::need(file.exists(path),
                                "No station data found. Add station_daily.csv next to app.R, or upload a CSV."))
    x <- read.csv(path, check.names = FALSE)
    names(x) <- gsub("[^A-Z0-9]", "", toupper(names(x)))
    shiny::validate(shiny::need("DATE" %in% names(x), "The file needs a date column."))
    x$DATE <- as.Date(x$DATE)
    x
  })
  
  # CAMS estimates for the same dates as the station data (archive starts Aug 2022)
  cams_daily <- reactive({
    st <- station(); rng <- range(st$DATE, na.rm = TRUE)
    start <- max(rng[1], as.Date("2022-08-01")); end <- min(rng[2], Sys.Date() - 1)
    shiny::validate(shiny::need(start <= end,
                                "Station dates do not overlap with the CAMS archive (available from Aug 2022)."))
    d <- tryCatch(get_air_range(23.81, 90.41, start, end), error = function(e) NULL)
    shiny::validate(shiny::need(!is.null(d), "Could not load CAMS data for these dates."))
    out <- d |>
      group_by(DATE = as.Date(time, tz = "Asia/Dhaka")) |>
      summarise(across(all_of(unname(pollutants)), function(v) mean(v, na.rm = TRUE)))
    out <- as.data.frame(out)
    names(out) <- c("DATE", unname(colmap[names(out)[-1]]))
    out
  })
  
  output$cmp <- renderPlotly({
    st <- station(); cm <- cams_daily(); col <- colmap[[input$pol]]
    shiny::validate(shiny::need(col %in% names(st), paste("Your file has no", col, "column.")))
    j <- merge(data.frame(date = st$DATE, station = st[[col]]),
               data.frame(date = cm$DATE, cams = cm[[col]]), by = "date")
    shiny::validate(shiny::need(nrow(j) > 0, "No overlapping dates between your file and the CAMS data."))
    plot_ly(j, x = ~date) |>
      add_lines(y = ~station, name = "Station", line = list(color = "#ff006e", width = 3)) |>
      add_lines(y = ~cams, name = "CAMS", line = list(color = "#3a86ff", width = 3)) |>
      style(y = ylab())
  })
  
  output$cmptab <- renderTable({
    st <- station(); cm <- cams_daily()
    do.call(rbind, lapply(intersect(unname(colmap), names(st)), function(col) {
      j <- merge(data.frame(date = st$DATE, o = st[[col]]),
                 data.frame(date = cm$DATE, m = cm[[col]]), by = "date")
      j <- j[complete.cases(j), ]
      if (nrow(j) < 3) return(NULL)
      data.frame(Pollutant = col, Days = nrow(j), RMSE = rmse(j$o, j$m),
                 Bias = mean(j$m - j$o), R2 = cor(j$o, j$m)^2)
    }))
  }, digits = 2)
  
  output$modeltab <- renderTable({
    m <- fres()$met
    data.frame(Pollutant = names(pollutants)[pollutants == input$pol], Model = m$Model,
               RMSE = m$RMSE, MAE = m$MAE, R2 = m$r^2)
  }, digits = 2)
  
  output$dl <- downloadHandler(
    filename = function() paste0("dhaka_air_", Sys.Date(), ".csv"),
    content  = function(file) write.csv(past(), file, row.names = FALSE)
  )
}

shinyApp(ui, server)