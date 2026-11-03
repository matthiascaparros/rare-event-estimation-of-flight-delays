# In this script we take out all the flights
# without delays of departure or of arrival from JFK airport

library(nycflights13)

flights_jfk_clean <- subset(flights,(origin == "JFK") &
                              (!is.na(dep_delay)) &
                              (!is.na(arr_delay)),
                            select = c(month, day, dep_delay, arr_delay))

write.csv(flights_jfk_clean, "data/jfk_flights.csv", row.names = FALSE)
