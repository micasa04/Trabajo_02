{smcl}
{title:epidemiologia}

{p 4 8 2}{cmd:epidemiologia} {it:VP FP FN VN} [{cmd:,} {opt l:evel(#)}]{p_end}

{pstd}Calcula sensibilidad, especificidad, VPP, VPN (IC de Wilson), LR+, LR-,
odds ratio diagnostico (IC logaritmico) e indice de Youden.{p_end}

{title:Resultados almacenados (r())}
{pstd}r(sens), r(sens_lb), r(sens_ub), r(espec), r(vpp), r(vpn), r(lr_pos),
r(lr_neg), r(or), r(or_lb), r(or_ub), r(youden) y la matriz r(resultados).{p_end}

{title:Ejemplo}
{phang}{cmd:. epidemiologia 11 34 2 294}{p_end}
