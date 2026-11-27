env <- new.env(parent = globalenv())
source("scripts/model-runs/HighFrequencyFunctions.R", local = env)
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

quotes <- data.frame(
  Ask = c(1.1, 1.1, 1.3, 1.0, 1.0),
  Bid = c(0.9, 0.9, 1.2, 0.9, 0.8),
  id = 1:5
)
pure <- env$Cleaning_High_Frequency(quotes, 10)
stopifnot(isTRUE(all.equal(pure$Pure, c(9.5, 9.5, 12.5, 9.5, 9.5))),
          identical(pure$Return, c(0, 0, 3, -3, 0)),
          identical(pure$Return, c(0, diff(pure$Pure))),
          identical(pure$id, quotes$id))
bid <- env$Cleaning_High_Frequency_bid(quotes, 10)
ask <- env$Cleaning_High_Frequency_ask(quotes, 10)
stopifnot(identical(bid$BidTick, round(quotes$Bid * 10)),
          identical(bid$Return, c(0, diff(bid$BidTick))),
          identical(ask$AskTick, round(quotes$Ask * 10)),
          identical(ask$Return, c(0, diff(ask$AskTick))))
mid <- env$Cleaning_High_Frequency_mid(quotes, 10)
stopifnot(isTRUE(all.equal(mid$Pure, c(9.5, 9.5, 12.5, 9.5, 8.5))),
          identical(mid$Return, c(0, diff(mid$Pure))))

cleaners <- list(env$Cleaning_High_Frequency, env$Cleaning_High_Frequency_bid,
                 env$Cleaning_High_Frequency_ask, env$Cleaning_High_Frequency_mid)
for (clean in cleaners) {
  single <- clean(quotes[1, ], 10)
  empty <- clean(quotes[FALSE, ], 10)
  stopifnot(nrow(single) == 1L, identical(single$Return, 0),
            nrow(empty) == 0L, length(empty$Return) == 0L,
            fails(clean(quotes, 0)), fails(clean(quotes, NA_real_)),
            fails(clean(data.frame(Ask = 1), 10)),
            fails(clean(data.frame(Ask = NA_real_, Bid = 1), 10)))
}
for (clean in list(env$Cleaning_High_Frequency, env$Cleaning_High_Frequency_mid)) {
  stopifnot(fails(clean(data.frame(Ask = 1.05, Bid = 0.9), 10)),
            fails(clean(data.frame(Ask = 1, Bid = 1), 10)),
            fails(clean(data.frame(Ask = 0.9, Bid = 1), 10)))
  near_grid <- clean(data.frame(Ask = 1.1 + 1e-12, Bid = 0.9), 10)
  stopifnot(near_grid$AskTick == 11, near_grid$Pure == 9.5)
}
stopifnot(fails(env$Cleaning_High_Frequency_bid(
  data.frame(Ask = c(-1e308, 1e308), Bid = c(-1e308, 1e308)), 1
)))

returns <- env$Returns_High_Frequency(data.frame(Return = c(0, 2, -3, 0, 1)))
stopifnot(identical(returns$all_returns, c(2, -3, 1)),
          identical(returns$positive, c(2, 1)),
          identical(returns$negative, -3),
          returns$positive_proportion == 2 / 5,
          returns$negative_proportion == 1 / 5,
          returns$zero_proportion == 2 / 5)
stopifnot(fails(env$Returns_High_Frequency(data.frame(Return = numeric()))),
          fails(env$Returns_High_Frequency(data.frame(Return = c(0, 0.2)))),
          fails(env$Returns_High_Frequency(data.frame(Return = NA_real_))),
          fails(env$Returns_High_Frequency(data.frame(other = 1))))

data <- data.frame(timestamp = c(1000, 1200, 1500, 2200, 2200, 4500),
                   Return = c(0, 1, 0, -1, 2, 0))
arrival <- env$Interarival_High_Frequency(data)
stopifnot(identical(arrival$interarivalTimes, c(NA_real_, 1, 0)),
          identical(arrival$df$timediff, c(NA_real_, 200, 300, 700, 0, 2300)),
          identical(arrival$df$jumps, c(0, 1, 0, 1, 1, 0)))
stopifnot(identical(env$Interarival_High_Frequency(
  data.frame(timestamp = c(1, 2), Return = c(0, 0))
)$interarivalTimes, numeric()),
identical(env$Interarival_High_Frequency(
  data.frame(timestamp = 1, Return = 1)
)$interarivalTimes, NA_real_),
length(env$Interarival_High_Frequency(
  data.frame(timestamp = numeric(), Return = numeric())
)$interarivalTimes) == 0L)
stopifnot(fails(env$Interarival_High_Frequency(data.frame(timestamp = c(2, 1),
                                                           Return = c(1, -1)))),
          fails(env$Interarival_High_Frequency(data.frame(timestamp = NA_real_,
                                                           Return = 1))),
          fails(env$Interarival_High_Frequency(data.frame(timestamp = 1,
                                                           Return = 0.5))),
          fails(env$Interarival_High_Frequency(data.frame(Return = 1))),
          fails(env$Interarival_High_Frequency(
            data.frame(timestamp = c(-1e308, 0, 1e308), Return = c(1, 0, -1))
          )))
