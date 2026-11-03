# Exploration of the cleaned JFK data:

library(nycflights13)

data <- read.csv("data/jfk_flights.csv")

flights_jfk_all <- subset(flights,(origin == "JFK"))
total <- nrow(flights_jfk_all)
kept <- nrow(data)
removed <- total - kept
cat(sprintf("JFK flights: %d, kept: %d, removed: %d (%.3f %%)\n",
            total, kept, removed, 100 * removed / total))

cat("\n")

proba <- c(0.99, 0.999, 0.9999)
stats <- function(x) c(min = min(x), median = median(x), mean = mean(x),
                       max = max(x), quantile(x, proba))
tab <- rbind(departure = stats(data$dep_delay),
             arrival   = stats(data$arr_delay))
print(round(tab, 1))

cat("\n")

cat(sprintf("Correlation between departure delays and arrival delays: %.3f\n",
            cor(data$dep_delay, data$arr_delay)))

exploration <- list(total = total, kept = kept, removed = removed,
  summary_departure = summary(data$dep_delay),
  summary_arrival = summary(data$arr_delay),
  quantiles_dep = quantile(data$dep_delay, proba),
  quantiles_arr = quantile(data$arr_delay, proba),
  correlation = cor(data$dep_delay, data$arr_delay)
)
saveRDS(exploration, "results/data_resume.rds")