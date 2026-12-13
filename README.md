# Trabajo_02
# Herramienta epidemiológica dual (R + Stata)

Cálculo de indicadores de rendimiento diagnóstico y medidas de asociación a partir de una tabla de contingencia 2 × 2, con dos implementaciones equivalentes: un **paquete de R** y un **comando de Stata**, ambos instalables directamente desde este repositorio.

Práctica II (Temas 9 y 10) · Software para la Gestión de Bases de Datos · Curso 2026-2027

**Autores:** Miguel Estecha, Gohan García, Alejandro Arévalo, Lidia Hernández y Miguel Casado

---

## 1. Descripción y objetivo

A partir de los cuatro recuentos de una tabla 2 × 2 que compara una prueba diagnóstica con la condición real:

|                       | Enfermo / Evento (D+) | Sano / No evento (D−) |
|-----------------------|:---------------------:|:---------------------:|
| **Prueba positiva (T+)** | VP                    | FP                    |
| **Prueba negativa (T−)** | FN                    | VN                    |

la herramienta calcula:

| Indicador | Con IC 95 % |
|---|:---:|
| Sensibilidad | Sí (Wilson) |
| Especificidad | Sí (Wilson) |
| Valor predictivo positivo (VPP) | Sí (Wilson) |
| Valor predictivo negativo (VPN) | Sí (Wilson) |
| Razón de verosimilitud positiva (LR+) | No |
| Razón de verosimilitud negativa (LR−) | No |
| Odds ratio diagnóstico (OR) | Sí (logarítmico / Woolf) |
| Índice de Youden (J) | No |

Ambas implementaciones usan **los mismos procedimientos** y dan resultados coincidentes hasta el cuarto decimal.

## 2. Organización del repositorio

```
Trabajo_02/
├── README.md                  Este documento
├── DESCRIPTION                Metadatos del paquete de R
├── NAMESPACE                  Exportaciones del paquete de R
├── .Rbuildignore              Ficheros excluidos del paquete de R
├── R/
│   └── epidemiologia.R        Código fuente del paquete de R
├── man/
│   └── epidemiologia.Rd       Documentación de la función en R
├── tests/
│   └── pruebas.R              Pruebas de validación en R
└── stata/
    ├── stata.toc              Índice del paquete de Stata
    ├── epidemiologia.pkg      Descripción e instalación del paquete de Stata
    ├── epidemiologia.ado      Comando de Stata
    └── epidemiologia.sthlp    Ayuda del comando de Stata
```

## 3. Instalación y uso

### 3.1. R

Desde una sesión limpia de R:

```r
install.packages("remotes")   # solo si no está instalado
remotes::install_github("micasa04/Trabajo_02")
library(epidemiologia)
```

Uso:

```r
epidemiologia(VP = 11, FP = 34, FN = 2, VN = 294)
epidemiologia(VP = 11, FP = 34, FN = 2, VN = 294, conf.level = 0.99)
```

Ayuda: `?epidemiologia`

### 3.2. Stata

Desde una sesión limpia de Stata:

```stata
net install epidemiologia, from("https://raw.githubusercontent.com/micasa04/Trabajo_02/main/stata/") replace
```

Uso:

```stata
epidemiologia 11 34 2 294
epidemiologia 11 34 2 294, level(99)
```

Ayuda: `help epidemiologia`

## 4. Argumentos de entrada y resultados

### 4.1. Argumentos

| Argumento | Significado | R | Stata |
|---|---|---|---|
| VP | Verdaderos positivos (T+, D+) | `VP = 1.er argumento posicional` | 1.er argumento posicional |
| FP | Falsos positivos (T+, D−) | `FP = 2.º argumento` | 2.º argumento |
| FN | Falsos negativos (T−, D+) | `FN = 3.er argumento` | 3.er argumento |
| VN | Verdaderos negativos (T−, D−) | `VN = 4.º argumento` | 4.º argumento |
| Nivel de confianza | Por defecto 95 % | `conf.level = 0.95` (entre 0 y 1) | `level(95)` (entre 0 y 100) |

En Stata el orden es siempre **VP FP FN VN**.

### 4.2. Resultados

**R.** Devuelve un `data.frame` de 8 filas con las columnas `Indicador`, `Estimacion`, `IC95_inferior` e `IC95_superior`.

**Stata.** Muestra una tabla por pantalla y guarda los resultados en `r()` para usarlos después (`return list`):

| Resultado | Contenido |
|---|---|
| `r(sens)`, `r(sens_lb)`, `r(sens_ub)` | Sensibilidad e IC |
| `r(espec)`, `r(espec_lb)`, `r(espec_ub)` | Especificidad e IC |
| `r(vpp)`, `r(vpp_lb)`, `r(vpp_ub)` | VPP e IC |
| `r(vpn)`, `r(vpn_lb)`, `r(vpn_ub)` | VPN e IC |
| `r(lr_pos)`, `r(lr_neg)` | LR+ y LR− |
| `r(or)`, `r(or_lb)`, `r(or_ub)` | OR diagnóstico e IC |
| `r(youden)` | Índice de Youden |
| `r(VP)`, `r(FP)`, `r(FN)`, `r(VN)`, `r(level)` | Datos de entrada |
| `r(resultados)` | Matriz 8 × 3 (estimación, IC inferior, IC superior) |

Ejemplo de recuperación posterior:

```stata
epidemiologia 11 34 2 294
display r(sens)
matrix list r(resultados)
```

## 5. Indicadores y métodos estadísticos

Sea n_D = VP + FN, n_S = VN + FP, n_T+ = VP + FP y n_T− = VN + FN.

| Indicador | Fórmula |
|---|---|
| Sensibilidad | VP / (VP + FN) |
| Especificidad | VN / (VN + FP) |
| VPP | VP / (VP + FP) |
| VPN | VN / (VN + FN) |
| LR+ | Sensibilidad / (1 − Especificidad) |
| LR− | (1 − Sensibilidad) / Especificidad |
| OR diagnóstico | (VP · VN) / (FP · FN) |
| Índice de Youden | Sensibilidad + Especificidad − 1 |

### 5.1. IC de Wilson (sensibilidad, especificidad, VPP y VPN)

Para una proporción p = x/n y z = Φ⁻¹(1 − α/2):

```
centro   = (p + z²/(2n)) / (1 + z²/n)
amplitud = z / (1 + z²/n) · sqrt( p(1−p)/n + z²/(4n²) )
IC       = [ max(0, centro − amplitud) , min(1, centro + amplitud) ]
```

### 5.2. IC logarítmico o de Woolf (OR diagnóstico)

```
ln(OR) = ln(VP) + ln(VN) − ln(FP) − ln(FN)
EE     = sqrt( 1/VP + 1/FP + 1/FN + 1/VN )
IC     = exp( ln(OR) ± z · EE )
```

## 6. Justificación de las decisiones metodológicas

- **Wilson para proporciones.** Es el método recomendado frente al intervalo de Wald (Brown, Cai y DasGupta, 2001; Newcombe, 1998). Mantiene una cobertura cercana a la nominal con muestras pequeñas y proporciones próximas a 0 o 1, y siempre produce límites dentro de [0, 1]. Esto importa en este caso clínico, donde la sensibilidad se basa en solo 13 enfermos.
- **VPP y VPN como proporciones binomiales.** Se tratan como proporciones con su IC de Wilson. Son válidos para la prevalencia de la muestra; si la prevalencia del estudio no coincide con la de la población de uso, los valores predictivos no son extrapolables.
- **Woolf para el OR.** Es el método clásico, tiene fórmula cerrada y es fácil de replicar exactamente en dos lenguajes (Woolf, 1955; Glas et al., 2003).
- **Sin corrección de continuidad en el OR.** Si alguna celda es 0, no se añade 0,5 (corrección de Haldane-Anscombe): el IC queda como no definido para no alterar la estimación puntual.
- **Sin IC para LR+, LR− y Youden.** El enunciado no los exige. Los LR se calculan con las estimaciones puntuales (Deeks y Altman, 2004).
- **Sin redondeo intermedio.** Todos los cálculos usan precisión doble y solo se redondea al mostrar.

## 7. Validación de argumentos y situaciones límite

### 7.1. Entradas no válidas (error controlado)

Ambas implementaciones detienen la ejecución con un mensaje de error en estos casos:

| Situación | Ejemplo | Resultado |
|---|---|---|
| Recuento negativo | `-1 20 10 90` | Error: debe ser entero, finito y no negativo |
| Recuento decimal | `10.5 20 10 90` | Error |
| Valor no numérico | `"80"` (R) / `abc` (Stata) | Error |
| Valor faltante o infinito | `NA`, `Inf` | Error |
| Número de argumentos incorrecto | `1 2 3` | Error (Stata; en R, error de argumento ausente) |
| Tabla vacía | `0 0 0 0` | Error: la tabla no puede estar vacía |
| Nivel de confianza fuera de rango | `conf.level = 1.5` / `level(150)` | Error |

En Stata el código de retorno es `r(198)`.

### 7.2. Resultados no definidos

La tabla es válida pero algún indicador no se puede calcular:

| Situación | Ejemplo | Comportamiento |
|---|---|---|
| Sin enfermos (VP + FN = 0) | `0 20 0 90` | Sensibilidad, su IC y Youden: `NA` |
| Sin sanos (VN + FP = 0) | `10 0 5 0` | Especificidad, su IC y Youden: `NA` |
| Sin positivos (VP + FP = 0) | `0 0 5 90` | VPP y su IC: `NA` |
| Sin negativos (VN + FN = 0) | `10 20 0 0` | VPN y su IC: `NA` |
| Alguna celda igual a 0 | `0 20 10 90` | IC del OR: `NA` |
| Denominador 0 y numerador ≠ 0 | `FP = 0` con VP·VN > 0 | OR: `Inf` en R; en Stata se muestra `Inf` y se guarda `.` |
| 0 / 0 | `0 0 0 90` | `NA` |

**Diferencia R / Stata.** Stata no tiene valor infinito: el comando muestra `Inf` por pantalla pero almacena un valor faltante (`.`) en `r()`. Los indicadores no definidos son `NA` en R y `.` en Stata.

### 7.3. Pruebas realizadas

Las pruebas de R están en `tests/pruebas.R`. Los mismos escenarios se ejecutaron en Stata. Al realizarlas se observa que ambas plataformas presentan comportamientos equivalentes ante los distintos escenarios.

Los resultados se muestran en la siguiente Tabla Resumen, donde se presentan capturas de pantalla tanto de Stata como de R, en función del comando ejecutado:

| Escenario | Entrada | R | Stata |
|---|---|:---:|:---:|
| Caso clínico común | 11, 34, 2, 294 | <img width="652" alt="Caso clínico R" src="https://github.com/user-attachments/assets/684b0f51-e5d9-4eca-90f4-805a352b955d" /> | <img width="473" alt="Caso clínico Stata" src="https://github.com/user-attachments/assets/92a13fe4-a4c4-45ec-8875-1080d688da17" /> |
| Recuentos habituales | 80, 20, 10, 90 | <img width="403" height="119" alt="R_recuentos_habituales" src="https://github.com/user-attachments/assets/18d5dc72-8a82-422f-bfce-0ca15e269ba0" />| <img width="458" height="212" alt="stata_recuentos_habituales" src="https://github.com/user-attachments/assets/240f4330-f826-4cd2-9b1e-a2878c6329cc" />|
| Un recuento igual a cero | 0, 20, 10, 90 | <img width="401" height="123" alt="R_recuento_cero" src="https://github.com/user-attachments/assets/9a062d95-7aa2-47e0-9006-8d926bdf612e" />| <img width="480" height="219" alt="stata_recuento_cero" src="https://github.com/user-attachments/assets/86fe83f1-8657-43e9-92fe-2938fe46e6fb" />|
| Tabla vacía | 0, 0, 0, 0 | <img width="383" height="65" alt="R_tabla_vacia" src="https://github.com/user-attachments/assets/ee0daa24-095f-414d-95c2-7db2ed3a382f" />| <img width="275" height="53" alt="stata_tabla_vacia" src="https://github.com/user-attachments/assets/073c3a0b-4ce4-40a5-b3dd-989bf2221418" />|
| Recuento negativo | −1, 20, 10, 90 | <img width="386" height="65" alt="R_recuento_negativo" src="https://github.com/user-attachments/assets/7d5f3b56-5609-4925-9e1b-7dfb53409bc1" />| <img width="353" height="50" alt="stata_recuento_negativo" src="https://github.com/user-attachments/assets/d95e73da-2658-4c07-880e-97356a0dc838" />|
| Recuento decimal | 10.5, 20, 10, 90 | <img width="357" height="66" alt="R_recuento_decimal" src="https://github.com/user-attachments/assets/0feb9506-ec1b-4968-8adf-91438cb12ddc" />| <img width="344" height="49" alt="stata_recuento_decimal" src="https://github.com/user-attachments/assets/d89967ed-e881-4eaf-b3a7-2d91c17dc442" />|
| Argumento no numérico | "80" / abc | <img width="383" height="63" alt="R_argumento_no_numerico" src="https://github.com/user-attachments/assets/c993f212-1fb1-4a57-83f8-ae13040492fa" />| <img width="346" height="59" alt="stata_argumento_no_numerico" src="https://github.com/user-attachments/assets/970b188e-9194-4203-8b66-5c6f27636252" />|
| Nivel de confianza inválido | conf.level 1.5 / level 150 | <img width="497" height="71" alt="R_nivel_confianza_invalido" src="https://github.com/user-attachments/assets/c2b0ef1f-e3f4-4769-b307-dcac228089a4" />| <img width="315" height="44" alt="stata_nivel_confianza_invalido" src="https://github.com/user-attachments/assets/639c826f-36db-4359-8605-7c0a8f4644dc" />|
| Sin enfermos | 0, 20, 0, 90 | <img width="387" height="123" alt="R_sin enfermos" src="https://github.com/user-attachments/assets/3bc6392f-b32c-483b-8945-81348195193a" />| <img width="476" height="220" alt="stata_sin_enfermos" src="https://github.com/user-attachments/assets/92ca905c-54cc-4829-8060-2b93c1d63e1d" />|

## 8. Comparación de resultados entre R y Stata

Caso clínico común (VP = 11, FP = 34, FN = 2, VN = 294), redondeado a 4 decimales:

| Indicador | Estimación | IC inferior | IC superior | R = Stata |
|---|---:|---:|---:|:---:|
| Sensibilidad | 0,8462 | 0,5777 | 0,9567 | Sí |
| Especificidad | 0,8963 | 0,8586 | 0,9249 | Sí |
| VPP | 0,2444 | 0,1424 | 0,3867 | Sí |
| VPN | 0,9932 | 0,9757 | 0,9981 | Sí |
| LR+ | 8,1629 | – | – | Sí |
| LR− | 0,1716 | – | – | Sí |
| OR diagnóstico | 47,5588 | 10,1155 | 223,6026 | Sí |
| Índice de Youden | 0,7425 | – | – | Sí |

[COMPLETAR: si se hace una comparación automática de más escenarios, describir aquí el procedimiento y el resultado.]

### Validación con una referencia externa

La coincidencia entre R y Stata no basta para garantizar la corrección, así que los resultados se contrastaron con herramientas independientes:

- **IC de Wilson:** comando `cii proportions` de Stata y la función `BinomCI(..., method = "wilson")` del paquete `DescTools` de R.
- **OR e IC de Woolf:** comando `cci` de Stata con la opción `woolf`.

```stata
* Sensibilidad (x = VP, n = VP + FN)
cii proportions 13 11, wilson
* Especificidad (x = VN, n = VN + FP)
cii proportions 328 294, wilson
* VPP (x = VP, n = VP + FP)
cii proportions 45 11, wilson
* VPN (x = VN, n = VN + FN)
cii proportions 296 294, wilson
* OR diagnóstico con IC de Woolf
cci 11 34 2 294, woolf
```

```r
library(DescTools)
BinomCI(11, 13,  method = "wilson")   # sensibilidad
BinomCI(294, 328, method = "wilson")  # especificidad
BinomCI(11, 45,  method = "wilson")   # VPP
BinomCI(294, 296, method = "wilson")  # VPN
```

Resultado de la comparación: Los resultados coinciden.
Captura de Stata:
<img width="715" height="737" alt="image" src="https://github.com/user-attachments/assets/7e49a172-597d-44c1-bc12-6fab6ec89639" />

Captura de R:
<img width="586" height="245" alt="image" src="https://github.com/user-attachments/assets/0c49f203-65f9-4d00-b730-f1632564c684" />

## 9. Desarrollo del proyecto y control de versiones

### 9.1. Organización del trabajo

El desarrollo del proyecto se ha planteado de forma colaborativa entre los cinco integrantes del grupo, distribuyendo las tareas en diferentes bloques de trabajo:

- **Miguel Estecha:** investigación de los fundamentos estadísticos de los indicadores epidemiológicos, selección de los métodos de cálculo de los intervalos de confianza y justificación de las decisiones metodológicas.
- **Gohan García:** desarrollo de la implementación en Stata, preparación de los archivos necesarios para su instalación y documentación del comando.
- **Alejandro Arévalo:** diseño de los escenarios de validación, comprobación de los resultados mediante herramientas estadísticas independientes y comparación de las implementaciones de R y Stata.
- **Lidia Hernández:** elaboración y revisión de la documentación del proyecto, organización del README y recopilación de las pruebas y evidencias de funcionamiento.
- **Miguel Casado:** desarrollo de la implementación en R, preparación de la estructura del paquete e integración de las diferentes partes del proyecto en el repositorio de GitHub.

La distribución de tareas se ha complementado con la revisión conjunta de los procedimientos estadísticos, las implementaciones y los resultados obtenidos, con el objetivo de garantizar la coherencia entre ambas herramientas.

La incorporación de las modificaciones al repositorio se ha centralizado principalmente en uno de los integrantes para facilitar la integración del código y la organización de los archivos.

### 9.2. Control de versiones mediante Git y GitHub

Para gestionar el desarrollo del proyecto se ha utilizado Git como sistema de control de versiones y GitHub como plataforma de alojamiento y colaboración.

Las modificaciones realizadas durante el desarrollo se han incorporado al repositorio mediante diferentes *commits*, permitiendo consultar la evolución del código, identificar los cambios introducidos y mantener un registro de las distintas etapas del proyecto.

El repositorio contiene el código fuente de ambas implementaciones, los archivos necesarios para su instalación, la documentación y los scripts de comprobación. La separación de las implementaciones de R y Stata en diferentes directorios ha facilitado la organización y el mantenimiento del proyecto.

Asimismo, el carácter público del repositorio favorece la reproducibilidad y reutilización de la herramienta, permitiendo su instalación directamente desde los respectivos entornos estadísticos.

### 9.3. Principales incidencias técnicas y soluciones adoptadas

Una de las principales dificultades técnicas del proyecto ha sido integrar dos lenguajes de programación diferentes en un único repositorio, garantizando que ambas implementaciones pudieran instalarse de forma independiente. Para resolver esta cuestión, se ha mantenido la estructura del paquete de R en la raíz del repositorio, mientras que los archivos correspondientes a Stata se han organizado en un directorio específico. Se han incorporado los archivos de configuración necesarios para permitir la instalación directa desde GitHub mediante `install_github()` en R y `net install` en Stata.

Otra dificultad ha sido el tratamiento de las divisiones por cero y de los indicadores no definidos, especialmente cuando alguno de los recuentos de la tabla de contingencia es igual a cero. Para ello, se han incorporado comprobaciones previas y mecanismos de división segura que permiten gestionar estas situaciones sin provocar errores inesperados durante la ejecución.

También ha sido necesario considerar las diferencias entre ambos lenguajes en la representación de valores no definidos e infinitos. Mientras que R permite representar estos resultados mediante `NA` e `Inf`, Stata no dispone de una representación numérica equivalente para el infinito. Por este motivo, en Stata los resultados infinitos se muestran como `Inf` por pantalla, aunque internamente se almacenan como valores faltantes (`.`). Esta diferencia se ha documentado para facilitar la interpretación de los resultados.

Por otra parte, para garantizar la equivalencia numérica entre las dos implementaciones, se han utilizado las mismas expresiones matemáticas y procedimientos estadísticos para el cálculo de las estimaciones puntuales y de sus intervalos de confianza. Se ha evitado el redondeo de los resultados intermedios, manteniendo la precisión de los cálculos y aplicando el redondeo únicamente en su presentación.

Finalmente, se han incorporado mecanismos de validación de los argumentos de entrada para detectar recuentos negativos, valores decimales, argumentos no numéricos, tablas vacías y niveles de confianza no válidos. Estas comprobaciones permiten proporcionar mensajes de error controlados y mantener un comportamiento coherente entre ambas implementaciones.

## 10. Referencias

- Brown, L. D., Cai, T. T. y DasGupta, A. (2001). Interval estimation for a binomial proportion. *Statistical Science*, 16(2), 101-133.
- Deeks, J. J. y Altman, D. G. (2004). Diagnostic tests 4: likelihood ratios. *BMJ*, 329, 168-169.
- Glas, A. S., Lijmer, J. G., Prins, M. H., Bonsel, G. J. y Bossuyt, P. M. M. (2003). The diagnostic odds ratio: a single indicator of test performance. *Journal of Clinical Epidemiology*, 56(11), 1129-1135.
- Newcombe, R. G. (1998). Two-sided confidence intervals for the single proportion: comparison of seven methods. *Statistics in Medicine*, 17(8), 857-872.
- Wilson, E. B. (1927). Probable inference, the law of succession, and statistical inference. *Journal of the American Statistical Association*, 22(158), 209-212.
- Woolf, B. (1955). On estimating the relation between blood group and disease. *Annals of Human Genetics*, 19(4), 251-253.
- Youden, W. J. (1950). Index for rating diagnostic tests. *Cancer*, 3(1), 32-35.
- Documentación de Stata: `cii`, `cci`, `net install`, programación de comandos `rclass`.
- Documentación de R: paquete `DescTools` (`BinomCI`), *Writing R Extensions* y paquete `remotes`.
