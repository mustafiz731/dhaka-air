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
box_cols <- c("#ff006e", "#fb5607", "#8338ec", "#3a86ff", "#06a77d", "#d81159")

# 24-hour limits in µg/m³ (check against the current gazette)
limits <- list(pm2_5 = c(WHO = 15, Bangladesh = 65),
               pm10  = c(WHO = 45, Bangladesh = 150))

aqi_labels <- c("Good", "Moderate", "Unhealthy for sensitive groups",
                "Unhealthy", "Very unhealthy", "Hazardous")
aqi_cols <- c("#00c853", "#ffc400", "#ff6d00", "#ff1744", "#aa00ff", "#880e4f")
aqi_i <- function(x) findInterval(x, c(0, 51, 101, 151, 201, 301))

get_air <- function(lat, lon) {
  url <- paste0(
    "https://air-quality-api.open-meteo.com/v1/air-quality?latitude=", lat,
    "&longitude=", lon,
    "&hourly=us_aqi,", paste(pollutants, collapse = ","),
    "&past_days=92&forecast_days=3&timezone=Asia%2FDhaka")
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

theme <- bs_theme(version = 5, bg = "#fbf8ff", fg = "#1f1147",
                  primary = "#7b2ff7", base_font = font_google("Poppins")) |>
  bs_add_rules("
    .navbar { background: linear-gradient(90deg,#7b2ff7,#f107a3,#ff7a00) !important; }
    .navbar * { color: #fff !important; }
    .card { border: 0; border-radius: 14px; box-shadow: 0 6px 20px rgba(123,47,247,.18); }
    .card-header { background: linear-gradient(90deg,#3a86ff,#8338ec); color: #fff; font-weight: 600; }
    .bslib-sidebar-layout > .sidebar { background: #efe5ff; }
  ")

ui <- page_navbar(
  title = "Dhaka Air Quality",
  theme = theme,
  fillable = FALSE,
  footer = div(style = "text-align:center;padding:14px;font-size:13px;color:#4a2c8a;",
               "Developed by ", tags$b("Mustafizur Rahman"),
               ", Quality, Environment, Health and Safety (QEHS), United Engineering and Power Services Limited (UEPSL), United Group."),
  sidebar = sidebar(
    selectInput("pol", "Pollutant", pollutants),
    sliderInput("days", "Past days to show", 7, 92, 30),
    downloadButton("dl", "Download hourly data"),
    helpText("Source: Open-Meteo (CAMS model estimates, not ground monitor readings).")
  ),
  nav_panel("Now",
            layout_columns(
              card(card_header("Current US AQI"), plotlyOutput("gauge", height = 300)),
              uiOutput("boxes"), col_widths = c(5, 7)),
            card(card_header("Next 3 days forecast"), plotlyOutput("fc"))),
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
                 card_header("Current US AQI by city"), leafletOutput("map", height = "100%")))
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
  
  output$boxes <- renderUI({
    x <- latest(dhaka())
    layout_column_wrap(width = "160px",
                       !!!lapply(seq_along(pollutants), function(i)
                         value_box(names(pollutants)[i],
                                   paste(round(x[[pollutants[i]]], 1), "µg/m³"),
                                   theme = value_box_theme(bg = box_cols[i], fg = "#ffffff"))))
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
  
  output$dl <- downloadHandler(
    filename = function() paste0("dhaka_air_", Sys.Date(), ".csv"),
    content  = function(file) write.csv(past(), file, row.names = FALSE)
  )
}

shinyApp(ui, server)