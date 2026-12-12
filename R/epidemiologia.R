#' Indicadores diagnosticos a partir de una tabla 2x2
#'
#' @param VP Verdaderos positivos.
#' @param FP Falsos positivos.
#' @param FN Falsos negativos.
#' @param VN Verdaderos negativos.
#' @param conf.level Nivel de confianza, entre 0 y 1 (por defecto 0.95).
#' @return Un data.frame con estimaciones e intervalos de confianza.
#' @export
#' @importFrom stats qnorm
epidemiologia <- function(VP, FP, FN, VN, conf.level = 0.95) {

  # Validacion de los cuatro valores
  argumentos <- list(VP = VP, FP = FP, FN = FN, VN = VN)

  for (nombre in names(argumentos)) {
    valor <- argumentos[[nombre]]
    if (!is.numeric(valor) ||
        length(valor) != 1 ||
        is.na(valor) ||
        !is.finite(valor) ||
        valor < 0 ||
        valor != floor(valor)) {
      stop(paste0("Error: ", nombre,
                  " debe ser un numero entero, finito y no negativo."))
    }
  }

  # Validacion del nivel de confianza
  if (!is.numeric(conf.level) ||
      length(conf.level) != 1 ||
      is.na(conf.level) ||
      !is.finite(conf.level) ||
      conf.level <= 0 ||
      conf.level >= 1) {
    stop("Error: conf.level debe estar entre 0 y 1.")
  }

  # Tabla vacia
  if (VP + FP + FN + VN == 0) {
    stop("Error: la tabla 2x2 no puede estar vacia.")
  }

  # Sensibilidad
  sensibilidad <- division_segura(VP, VP + FN)
  ic_sens <- ic_wilson(VP, VP + FN, conf.level)

  # Especificidad
  especificidad <- division_segura(VN, VN + FP)
  ic_espec <- ic_wilson(VN, VN + FP, conf.level)

  # Valor predictivo positivo
  VPP <- division_segura(VP, VP + FP)
  ic_VPP <- ic_wilson(VP, VP + FP, conf.level)

  # Valor predictivo negativo
  VPN <- division_segura(VN, VN + FN)
  ic_VPN <- ic_wilson(VN, VN + FN, conf.level)

  # Razones de verosimilitud
  LR_positiva <- division_segura(sensibilidad, 1 - especificidad)
  LR_negativa <- division_segura(1 - sensibilidad, especificidad)

  # Odds ratio diagnostico
  OR <- division_segura(VP * VN, FP * FN)

  # IC del OR (metodo logaritmico), solo si las cuatro celdas son positivas
  if (VP > 0 && FP > 0 && FN > 0 && VN > 0) {
    log_OR <- log(VP) + log(VN) - log(FP) - log(FN)
    error_OR <- sqrt((1 / VP) + (1 / FP) + (1 / FN) + (1 / VN))
    z <- qnorm(1 - (1 - conf.level) / 2)
    IC_OR_inf <- exp(log_OR - z * error_OR)
    IC_OR_sup <- exp(log_OR + z * error_OR)
  } else {
    IC_OR_inf <- NA_real_
    IC_OR_sup <- NA_real_
  }

  # Indice de Youden
  Youden <- sensibilidad + especificidad - 1

  # Organizar resultados
  resultados <- data.frame(
    Indicador = c("Sensibilidad", "Especificidad", "VPP", "VPN",
                  "LR+", "LR-", "Odds Ratio diagnostico",
                  "Indice de Youden"),
    Estimacion = c(sensibilidad, especificidad, VPP, VPN,
                   LR_positiva, LR_negativa, OR, Youden),
    IC95_inferior = c(ic_sens["inferior"], ic_espec["inferior"],
                      ic_VPP["inferior"], ic_VPN["inferior"],
                      NA_real_, NA_real_, IC_OR_inf, NA_real_),
    IC95_superior = c(ic_sens["superior"], ic_espec["superior"],
                      ic_VPP["superior"], ic_VPN["superior"],
                      NA_real_, NA_real_, IC_OR_sup, NA_real_),
    row.names = NULL
  )

  return(resultados)
}


# Intervalo de confianza de Wilson (funcion interna)
ic_wilson <- function(x, n, conf.level = 0.95) {
  if (n == 0) {
    return(c(inferior = NA_real_, superior = NA_real_))
  }
  z <- qnorm(1 - (1 - conf.level) / 2)
  p <- x / n
  denominador <- 1 + z^2 / n
  centro <- (p + z^2 / (2 * n)) / denominador
  amplitud <- (z / denominador) *
    sqrt((p * (1 - p) / n) + z^2 / (4 * n^2))
  c(inferior = max(0, centro - amplitud),
    superior = min(1, centro + amplitud))
}


# Division segura (funcion interna)
division_segura <- function(a, b) {
  if (is.na(a) || is.na(b)) {
    return(NA_real_)
  }
  if (b == 0) {
    if (a == 0) {
      return(NA_real_)
    } else {
      return(Inf)
    }
  }
  a / b
}
