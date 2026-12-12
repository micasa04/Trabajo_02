* Caso clinico comun
epidemiologia 11 34 2 294
return list
matrix list r(resultados), format(%9.4f)

* Caso 2: un recuento igual a cero
epidemiologia 0 20 10 90
assert r(sens) == 0

* Caso 8: sin enfermos -> sensibilidad no definida
epidemiologia 0 20 0 90
assert missing(r(sens))

* Errores controlados (deben fallar)
capture epidemiologia 0 0 0 0
assert _rc != 0                      // tabla vacia
capture epidemiologia -1 20 10 90
assert _rc != 0                      // negativos
capture epidemiologia 10.5 20 10 90
assert _rc != 0                      // decimales
capture epidemiologia 80 20 10 90, level(150)
assert _rc != 0                      // nivel invalido
capture epidemiologia abc 20 10 90
assert _rc != 0                      // no numerico
capture epidemiologia 1 2 3
assert _rc != 0                      // faltan argumentos

* Un error visible para la captura de pantalla
epidemiologia -1 20 10 90
