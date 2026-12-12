*! epidemiologia v1.0.0  Herramienta epidemiologica 2x2 (equivalente a la version en R)
program define epidemiologia, rclass
    version 14.0
    syntax anything(name=args) [, Level(real 95)]

    * ---------- Validacion de argumentos ----------
    local n : word count `args'
    if `n' != 4 {
        di as error "Error: se requieren exactamente 4 argumentos: VP FP FN VN."
        exit 198
    }

    local nombres VP FP FN VN
    forvalues i = 1/4 {
        local nom : word `i' of `nombres'
        local tok : word `i' of `args'
        local val = real("`tok'")
        if missing(`val') | `val' < 0 | `val' != floor(`val') {
            di as error "Error: `nom' debe ser un numero entero, finito y no negativo."
            exit 198
        }
        local `nom' = `val'
    }

    if `level' <= 0 | `level' >= 100 {
        di as error "Error: level() debe estar entre 0 y 100 (exclusivo)."
        exit 198
    }

    if `VP' + `FP' + `FN' + `VN' == 0 {
        di as error "Error: la tabla 2x2 no puede estar vacia."
        exit 198
    }

    local z = invnormal(1 - (1 - `level'/100)/2)

    * ---------- Sensibilidad ----------
    local nD = `VP' + `FN'
    local sens = cond(`nD' == 0, ., `VP'/`nD')
    _epi_wilson `VP' `nD' `z'
    local sens_lb = r(lb)
    local sens_ub = r(ub)

    * ---------- Especificidad ----------
    local nS = `VN' + `FP'
    local espec = cond(`nS' == 0, ., `VN'/`nS')
    _epi_wilson `VN' `nS' `z'
    local espec_lb = r(lb)
    local espec_ub = r(ub)

    * ---------- VPP ----------
    local nP = `VP' + `FP'
    local vpp = cond(`nP' == 0, ., `VP'/`nP')
    _epi_wilson `VP' `nP' `z'
    local vpp_lb = r(lb)
    local vpp_ub = r(ub)

    * ---------- VPN ----------
    local nN = `VN' + `FN'
    local vpn = cond(`nN' == 0, ., `VN'/`nN')
    _epi_wilson `VN' `nN' `z'
    local vpn_lb = r(lb)
    local vpn_ub = r(ub)

    * ---------- LR+ = sens / (1 - espec) ----------
    local lrp = .
    local lrp_inf = 0
    if missing(`sens') | missing(`espec') {
        local lrp = .
    }
    else if (1 - `espec') == 0 {
        if `sens' != 0 local lrp_inf = 1      // x/0 = Inf (en Stata se guarda como .)
    }
    else {
        local lrp = `sens' / (1 - `espec')
    }

    * ---------- LR- = (1 - sens) / espec ----------
    local lrn = .
    local lrn_inf = 0
    if missing(`sens') | missing(`espec') {
        local lrn = .
    }
    else if `espec' == 0 {
        if (1 - `sens') != 0 local lrn_inf = 1
    }
    else {
        local lrn = (1 - `sens') / `espec'
    }

    * ---------- Odds ratio diagnostico ----------
    local num_or = `VP' * `VN'
    local den_or = `FP' * `FN'
    local or = .
    local or_inf = 0
    if `den_or' == 0 {
        if `num_or' != 0 local or_inf = 1
    }
    else {
        local or = `num_or' / `den_or'
    }

    * IC del OR (metodo logaritmico), solo si las 4 celdas son > 0
    local or_lb = .
    local or_ub = .
    if `VP' > 0 & `FP' > 0 & `FN' > 0 & `VN' > 0 {
        local lor = ln(`VP') + ln(`VN') - ln(`FP') - ln(`FN')
        local se  = sqrt(1/`VP' + 1/`FP' + 1/`FN' + 1/`VN')
        local or_lb = exp(`lor' - `z'*`se')
        local or_ub = exp(`lor' + `z'*`se')
    }

    * ---------- Indice de Youden ----------
    local youden = `sens' + `espec' - 1

    * ---------- Salida por pantalla ----------
    di
    di as text "Tabla 2x2:  VP = " as result `VP' as text "  FP = " as result `FP' ///
       as text "  FN = " as result `FN' as text "  VN = " as result `VN'
    di as text "Nivel de confianza: " as result `level' as text "%"
    di as text "{hline 62}"
    di as text "  " %-24s "Indicador" %10s "Estimacion" %13s "IC inferior" %13s "IC superior"
    di as text "{hline 62}"
    _epi_row "Sensibilidad"          `sens'   `sens_lb'  `sens_ub'  0
    _epi_row "Especificidad"         `espec'  `espec_lb' `espec_ub' 0
    _epi_row "VPP"                   `vpp'    `vpp_lb'   `vpp_ub'   0
    _epi_row "VPN"                   `vpn'    `vpn_lb'   `vpn_ub'   0
    _epi_row "LR+"                   `lrp'    .          .          `lrp_inf'
    _epi_row "LR-"                   `lrn'    .          .          `lrn_inf'
    _epi_row "Odds Ratio diagnostico" `or'    `or_lb'    `or_ub'    `or_inf'
    _epi_row "Indice de Youden"      `youden' .          .          0
    di as text "{hline 62}"
    di as text "IC: Wilson (sens, espec, VPP, VPN) y logaritmico/Woolf (OR). NA = no definido."

    * ---------- Resultados en r() ----------
    tempname M
    matrix `M' = ( `sens',   `sens_lb',  `sens_ub'  \ ///
                   `espec',  `espec_lb', `espec_ub' \ ///
                   `vpp',    `vpp_lb',   `vpp_ub'   \ ///
                   `vpn',    `vpn_lb',   `vpn_ub'   \ ///
                   `lrp',    .,          .          \ ///
                   `lrn',    .,          .          \ ///
                   `or',     `or_lb',    `or_ub'    \ ///
                   `youden', .,          . )
    matrix rownames `M' = Sensibilidad Especificidad VPP VPN LR_pos LR_neg OR Youden
    matrix colnames `M' = Estimacion IC_inf IC_sup

    return scalar VP = `VP'
    return scalar FP = `FP'
    return scalar FN = `FN'
    return scalar VN = `VN'
    return scalar level = `level'
    return scalar sens = `sens'
    return scalar sens_lb = `sens_lb'
    return scalar sens_ub = `sens_ub'
    return scalar espec = `espec'
    return scalar espec_lb = `espec_lb'
    return scalar espec_ub = `espec_ub'
    return scalar vpp = `vpp'
    return scalar vpp_lb = `vpp_lb'
    return scalar vpp_ub = `vpp_ub'
    return scalar vpn = `vpn'
    return scalar vpn_lb = `vpn_lb'
    return scalar vpn_ub = `vpn_ub'
    return scalar lr_pos = `lrp'
    return scalar lr_neg = `lrn'
    return scalar or = `or'
    return scalar or_lb = `or_lb'
    return scalar or_ub = `or_ub'
    return scalar youden = `youden'
    return matrix resultados = `M'
end

* ---------- IC de Wilson ----------
program define _epi_wilson, rclass
    args x n z
    if `n' == 0 {
        return scalar lb = .
        return scalar ub = .
        exit
    }
    local p   = `x' / `n'
    local den = 1 + `z'^2 / `n'
    local cen = (`p' + `z'^2 / (2*`n')) / `den'
    local amp = (`z' / `den') * sqrt(`p'*(1 - `p')/`n' + `z'^2/(4*`n'^2))
    return scalar lb = max(0, `cen' - `amp')
    return scalar ub = min(1, `cen' + `amp')
end

* ---------- Fila de la tabla de salida ----------
program define _epi_row
    args nombre est lb ub inf
    local e = cond("`inf'" == "1", "Inf", cond(missing(`est'), "NA", string(`est', "%9.4f")))
    local l = cond(missing(`lb'), "-", string(`lb', "%9.4f"))
    local u = cond(missing(`ub'), "-", string(`ub', "%9.4f"))
    di as text "  " %-24s "`nombre'" as result %10s "`e'" %13s "`l'" %13s "`u'"
end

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
