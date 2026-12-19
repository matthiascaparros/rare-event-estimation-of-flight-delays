# In this script we keep the flights departing from JFK airport and we remove
# the ones with a missing departure delay or a missing arrival delay

library(nycflights13)

flights_jfk_clean <- subset(flights,(origin == "JFK") &
                              (!is.na(dep_delay)) &
                              (!is.na(arr_delay)),
                            select = c(month, day, dep_delay, arr_delay))

write.csv(flights_jfk_clean, "data/jfk_flights.csv", row.names = FALSE)
