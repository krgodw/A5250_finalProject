
### Kyle Godwin
### weather data retrieval and analysis

library(apsimx)
library(dplyr)
library(ggplot2)

# coordinates for study locations
AEA_ll <- c(-93.753264, 41.920547)

# download weather data 
AEA_iem <- get_iem_apsim_met(lonlat = AEA_ll,
                             dates = c("1995-01-01", "2026-12-05"))
AEA_pwr <- get_power_apsim_met(lonlat = AEA_ll,
                             dates = c("1995-01-01", "2026-12-05"))

# change iem radiation values to values from NASA power
AEA_iem$radn <- AEA_pwr$radn

AEA_iem <- impute_apsim_met(AEA_iem)   # linear interpolation across NAs
check_apsim_met(AEA_iem)

write_apsim_met(AEA_iem, wrt.dir = "C:/http://127.0.0.1:31519/graphics/plot_zoom_png?width=2560&height=1369Users/godwin/Documents/1_csm/project",
                filename = "AEA_wx.met")

# AEA weather plots from class
plot(AEA_iem, met.var = "rain", 
     cumulative = TRUE,
     climatology = TRUE,
     years = 2025:2026)

plot(AEA_iem, met.var = "rain",
     plot.type = "anomaly",
     cumulative = TRUE,
     climatology = TRUE,
     years = 2025:2026)

plot(AEA_iem, met.var = c("rain", "avg_maxt"),
     plot.type = "anomaly",
     summary = TRUE,
     cumulative = TRUE,
     climatology = TRUE,
     years = 2025:2026)


yr_of_interest <- 2025

# generate column for running total of annual rainfall
AEA_cum <- AEA_iem %>%
  arrange(year, day) %>%
  group_by(year) %>%
  mutate(cum_rain = cumsum(rain),
         cum_maxt = cumsum(maxt),
         cum_mint = cumsum(mint)) %>%
  ungroup()

# summary of historical rainfall data  
AEA_summary <- AEA_cum %>%
  filter(year != yr_of_interest) %>%
  group_by(day) %>%
  summarize(
    lo_rain = quantile(cum_rain, 0.10),
    hi_rain = quantile(cum_rain, 0.90),
    median_rain = median(cum_rain),
    mean_maxt = mean(maxt),
    mean_mint = mean(mint),
    lo_maxt = quantile(cum_maxt, 0.10),
    hi_maxt = quantile(cum_maxt, 0.90),
    median_maxt = median(cum_maxt),
    lo_mint = quantile(cum_mint, 0.10),
    hi_mint = quantile(cum_mint, 0.90),
    median_mint = median(cum_mint),
    .groups = "drop"
  )

# separate 2025 data from previous years  
yr_of_interest_data <- AEA_cum %>% filter(year == yr_of_interest)

# plot of cumulative rainfall for 2025 compared to historical
gg_rain <- ggplot() +
  geom_ribbon(data = AEA_summary, aes(x = day, ymin = lo_rain, ymax = hi_rain),
              fill = "grey80", alpha = 0.6) +
  geom_line(data = AEA_summary, aes(x = day, y = median_rain),
            color = "grey40", linetype = "dashed", linewidth = 0.6) +
  geom_line(data = yr_of_interest_data, aes(x = day, y = cum_rain),
            color = "firebrick", linewidth = 1.2) +
  labs(
    x = "Day of year",
    y = "Cumulative rainfall (mm)",
    title = paste(yr_of_interest, "cumulative rainfall vs. historical normal"),
    subtitle = "Band = 10th–90th percentile; dashed = median; red = 2025"
  ) +
  theme_minimal(base_size = 13)
  
gg_rain

#daily rainfall bar

gg_rain_daily <- ggplot(data = yr_of_interest_data, aes(x = day, y = rain)) +
  geom_col()

gg_rain_daily

# plot of daily max and min temp against the average
gg_temp <- ggplot() +
  geom_line(data = yr_of_interest_data, aes(x = day, y = maxt),
            color = "red") +
  geom_line(data = yr_of_interest_data, aes(x = day, y = mint),
            color = "blue") +
  geom_line(data = AEA_summary, aes(x = day, y = mean_maxt),
            color = "black", linetype = "dashed") +
  geom_line(data = AEA_summary, aes(x = day, y = mean_mint),
            color = "black", linetype = "dashed") +
  labs(
    x = "Day of year",
    y = "Daily temperature"
  )

gg_temp

# plot of cumulative temperatures
gg_maxt_mint <- ggplot() +
  geom_ribbon(data = AEA_summary, aes(x = day, ymin = lo_maxt, ymax = hi_maxt),
              fill = "grey80", alpha = 0.6) +
  geom_line(data = AEA_summary, aes(x = day, y = median_maxt),
            color = "grey40", linetype = "dashed", linewidth = 0.6) +
  geom_line(data = yr_of_interest_data, aes(x = day, y = cum_maxt),
            color = "red", linewidth = 1.2) +
  geom_ribbon(data = AEA_summary, aes(x = day, ymin = lo_mint, ymax = hi_mint),
              fill = "grey80", alpha = 0.6) +
  geom_line(data = AEA_summary, aes(x = day, y = median_mint),
            color = "grey40", linetype = "dashed", linewidth = 0.6) +
  geom_line(data = yr_of_interest_data, aes(x = day, y = cum_mint),
            color = "blue", linewidth = 1.2) +
  labs(
    x = "Day of year",
    y = "Cumulative temperature (C)",
    subtitle = "Band = 10th–90th percentile; dashed = median; red = 2025"
  ) +
  theme_minimal(base_size = 13)

gg_maxt_mint

