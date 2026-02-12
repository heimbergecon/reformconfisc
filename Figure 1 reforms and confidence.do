clear 
global PATH "/Users/philippheimberger/Desktop/Project ideas/Political economy of fiscal consolidation/R application/poleconfisc"

cd "$PATH"
global FIGUREDIR "$PATH/figures confidence effects"
global DATA "$PATH/data"
global TABLEDIR "$PATH/tables"

* graphstyle
grstyle clear
grstyle init
grstyle set grid
global grfont "P052"
graph set window fontface $grfont

global mblue  "0 114 189"    // AIPW (effect)
global mred   "217 83 25"     // zero line



//========================
// DATA
//========================
use "$DATA/data_poleconfisc_reforms_confidence.dta", clear

*========================
* Restrict sample: 1980–2020
*========================
keep if inrange(year, 1980, 2020)

encode ccode, gen(country_id)
sort country_id year
xtset country_id year, yearly

local tau = 0.5

// LP settings + confidence levels
local horizon = 4

local CI1 = 0.10   // 90% CI (two-sided)
local CI2 = 0.32   // ~68% CI (two-sided)
local z90 = abs(invnormal(`CI1'/2))
local z68 = abs(invnormal(`CI2'/2))

cap drop t h
gen t = _n
gen h = t - 1

* outcomes (confidence)
local vars     BUSINESSCONF CONSUMERCONF

* treatments
local treats   lmr_liber pmr_liber

* pretty labels for panel titles (rows/cols)
local ytitle1 "Business confidence"
local ytitle2 "Consumer confidence"
local ttitle1 "LMR"
local ttitle2 "PMR"


// Loop over treatments: estimate PS + AIPW-LP for both outcomes
foreach tr in `treats' {

    * define "other reform" (lagged control) depending on treatment
    local otherreform = cond("`tr'"=="lmr_liber","pmr_liber","lmr_liber")

    // Propensity score (probit) for the treatment
    pause on
    capture drop pihat0 pihat

    xi: probit `tr' ///
        L(1/1).RGROWTH L(1/1).RYIELD L(1/1).OGAP L(1/1).PDEBT ///
        L(1/1).unemp L(1/1).INFL ///
        L.`tr' L.`otherreform' ///
        i.country_id i.year
    outreg2 using "$TABLEDIR/probit_results_confidence_`tr'.xls", excel replace se dec(3) label

    predict pihat0

    * truncate for diagnostics if you want; AIPW below uses pihat0 (no truncation)
    gen pihat = pihat0
    replace pihat = .9 if pihat>.9 & pihat~=.
    replace pihat = .1 if pihat<.1 & pihat~=.

    sort country_id year
    xtset country_id year

    * Treatment indicator + weights (no truncation)
    capture drop a invwt
    gen a = `tr'
    gen invwt = a/pihat0 + (1-a)/(1-pihat0) if pihat0~=.


    // AIPW local projections – two confidence outcomes
    local ivar = 1
    foreach y in `vars' {

        * outcome-specific controls
        local cntrls ///
            L(1/1).RGROWTH L(1/1).RYIELD L(1/1).PDEBT L(1/1).OGAP ///
            L(1/1).unemp L(1/1).INFL ///
            L.`otherreform' ///
            L(1/1).`y'

        * preallocate IRF storage
        cap drop b_`tr'_`y' se_`tr'_`y' up90_`tr'_`y' lo90_`tr'_`y' up68_`tr'_`y' lo68_`tr'_`y'
        qui gen b_`tr'_`y'     = .
        qui gen se_`tr'_`y'    = .
        qui gen up90_`tr'_`y'  = .
        qui gen lo90_`tr'_`y'  = .
        qui gen up68_`tr'_`y'  = .
        qui gen lo68_`tr'_`y'  = .

        forvalues i = 0/`horizon' {

            local iname `i'

            * cumulative change from t-1 to t+i
            cap drop d`iname'_`tr'_`y'
            gen d`iname'_`tr'_`y' = (F`i'.`y' - L.`y')

            * Outcome regression with common slopes (restricted), weighted by invwt
            reg d`iname'_`tr'_`y' `tr' `cntrls' i.country_id i.year [pweight=invwt], cluster(country_id)

            gen samp = e(sample)

            predict mu0 if samp==1 & `tr'==0
            predict mu1 if samp==1 & `tr'==1
            replace mu0 = mu1 - _b[`tr'] if samp==1 & `tr'==1
            replace mu1 = mu0 + _b[`tr'] if samp==1 & `tr'==0

            * AIPW / DR1
            generate mdiff1 = (-(a-pihat0)*mu1/pihat0) - ((a-pihat0)*mu0/(1-pihat0))
            generate iptw   = (2*a-1)*d`iname'_`tr'_`y'*invwt
            generate dr1    = iptw + mdiff1

            qui gen ATE_IPWRA = 1
            qui reg dr1 ATE_IPWRA, nocons cluster(country_id)

            gen b_`tr'_`y'_h`iname' = _b[ATE_IPWRA]

            * robust SE from dr1
            sum dr1
            local dr1m = r(mean)
            gen Isq = (dr1-`dr1m')^2
            sum Isq
            gen se_`tr'_`y'_h`iname' = sqrt(r(mean)/r(N))

            * store IRF + CI bands
            qui replace b_`tr'_`y'     = b_`tr'_`y'_h`iname' if h==`i'
            qui replace se_`tr'_`y'    = se_`tr'_`y'_h`iname' if h==`i'
            qui replace up90_`tr'_`y'  = b_`tr'_`y'_h`iname' + `z90'*se_`tr'_`y'_h`iname' if h==`i'
            qui replace lo90_`tr'_`y'  = b_`tr'_`y'_h`iname' - `z90'*se_`tr'_`y'_h`iname' if h==`i'
            qui replace up68_`tr'_`y'  = b_`tr'_`y'_h`iname' + `z68'*se_`tr'_`y'_h`iname' if h==`i'
            qui replace lo68_`tr'_`y'  = b_`tr'_`y'_h`iname' - `z68'*se_`tr'_`y'_h`iname' if h==`i'

            * cleanup
            capture drop iptw Isq mdiff1 dr1 mu1 mu0 samp ATE_IPWRA
            capture scalar drop dr1m
        }

        * panel-specific title: row = outcome, col = treatment
        cap drop zero
        gen zero = 0

        local yttl = cond(`ivar'==1, "`ytitle1'", "`ytitle2'")
        local tttl = cond("`tr'"=="lmr_liber", "`ttitle1'", "`ttitle2'")

        tw ///
           (rarea up90_`tr'_`y' lo90_`tr'_`y' h, fcolor("$mblue%12")  lwidth(none)) ///
           (rarea up68_`tr'_`y' lo68_`tr'_`y' h, fcolor("$mblue%35")  lwidth(none)) ///
           (line  b_`tr'_`y' h, lcolor("$mblue")  lpattern(dash)  lwidth(thick)) ///
           (line  zero h,      lcolor("$mred")   lpattern(solid) lwidth(medthick)) ///
           if h<=`horizon', ///
           title("{bf:`yttl'}" " `tttl'", size(small) col(black) margin(b=2)) ///
           xtitle("Years", size(medsmall)) ///
           ytitle("change in index-points", margin(r=3) size(medsmall)) ///
           xlabel(0(1)`horizon') ///
           plotregion(color(white)) graphregion(color(white)) ///
           legend(off) ///
           name("aipw_`tr'_`y'", replace)

        graph export "$FIGUREDIR/irf_aipw_conf_`tr'_`y'.pdf", fontface($grfont) replace

        local ivar = `ivar' + 1
    }
}


// Plot
graph combine ///
    aipw_lmr_liber_BUSINESSCONF aipw_lmr_liber_CONSUMERCONF ///
    aipw_pmr_liber_BUSINESSCONF aipw_pmr_liber_CONSUMERCONF, ///
    cols(2) ///
    ycommon ///
    imargin(2 2 2 2) ///
    graphregion(color(white)) ///
    name("aipw_4panel_conf_lmr_pmr", replace)

graph export "$FIGUREDIR/irf_aipw_conf_4panel_lmr_pmr.png", ///
    width(4000) height(4000) replace
graph save "$FIGUREDIR/irf_aipw_conf_4panel_lmr_pmr.gph", replace

graph export "$FIGUREDIR/irf_aipw_conf_4panel_lmr_pmr.jpg", ///
    as(jpg) quality(100) width(6000) replace
