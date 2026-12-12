library(epidemiologia)

resultado <- epidemiologia(VP = 80, FP = 20, FN = 10, VN = 90)
stopifnot(is.data.frame(resultado), nrow(resultado) == 8)

caso_cero <- epidemiologia(VP = 0, FP = 20, FN = 10, VN = 90)
stopifnot(caso_cero$Estimacion[1] == 0)

stopifnot(inherits(try(epidemiologia(0, 0, 0, 0), silent = TRUE), "try-error"))
stopifnot(inherits(try(epidemiologia(-1, 20, 10, 90), silent = TRUE), "try-error"))
stopifnot(inherits(try(epidemiologia(10.5, 20, 10, 90), silent = TRUE), "try-error"))
stopifnot(inherits(try(epidemiologia("80", 20, 10, 90), silent = TRUE), "try-error"))
stopifnot(inherits(try(epidemiologia(80, 20, 10, 90, conf.level = 1.5), silent = TRUE), "try-error"))

sin_enfermos <- epidemiologia(VP = 0, FP = 20, FN = 0, VN = 90)
stopifnot(is.na(sin_enfermos$Estimacion[1]))

cat("Todas las pruebas de validacion se han superado.\n")
