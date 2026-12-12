\name{epidemiologia}
\alias{epidemiologia}
\title{Indicadores diagnosticos a partir de una tabla 2x2}
\description{
Calcula sensibilidad, especificidad, VPP, VPN, LR+, LR-, odds ratio
diagnostico e indice de Youden a partir de los cuatro recuentos de una
tabla de contingencia 2x2.
}
\usage{
epidemiologia(VP, FP, FN, VN, conf.level = 0.95)
}
\arguments{
  \item{VP}{Verdaderos positivos (entero no negativo).}
  \item{FP}{Falsos positivos (entero no negativo).}
  \item{FN}{Falsos negativos (entero no negativo).}
  \item{VN}{Verdaderos negativos (entero no negativo).}
  \item{conf.level}{Nivel de confianza, entre 0 y 1. Por defecto 0.95.}
}
\details{
Los intervalos de sensibilidad, especificidad, VPP y VPN se calculan con el
metodo de Wilson. El intervalo del odds ratio usa el metodo logaritmico
(Woolf) y solo se calcula si las cuatro celdas son mayores que cero. Los
indicadores con denominador cero devuelven \code{NA} o \code{Inf}.
}
\value{
Un \code{data.frame} con las columnas \code{Indicador}, \code{Estimacion},
\code{IC95_inferior} e \code{IC95_superior}.
}
\examples{
epidemiologia(VP = 11, FP = 34, FN = 2, VN = 294)
}
