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

global mblue  "0 114 189"
global mred   "217 83 25"


// DATA
use "$DATA/data_poleconfisc_reforms_confidence.dta", clear

* keep your macro log scaling (unchanged from template)

encode ccode, gen(country_id)
sort country_id year
xtset country_id year, yearly


// REGIMES: TOTAL_binary (Consolidation vs Non-consolidation)
cap drop CONSOL NONCONSOL fisc_state fisc_state_lbl
gen byte CONSOL    = (TOTAL_binary==1) if !missing(TOTAL_binary)
gen byte NONCONSOL = (TOTAL_binary==0) if !missing(TOTAL_binary)

label var CONSOL    "Regime: Consolidation (TOTAL_binary==1)"
label var NONCONSOL "Regime: Non-consolidation (TOTAL_binary==0)"

assert (CONSOL + NONCONSOL == 1) if !missing(TOTAL_binary)

gen byte fisc_state = .
replace fisc_state = 1 if CONSOL==1
replace fisc_state = 2 if NONCONSOL==1
label define fisc_state 1 "Consolidation" 2 "Non-consolidation", replace
label values fisc_state fisc_state
label var fisc_state "Fiscal regime (TOTAL_binary)"

gen str16 fisc_state_lbl = ""
replace fisc_state_lbl = "Consolidation"     if fisc_state==1
replace fisc_state_lbl = "Non-consolidation" if fisc_state==2

tab fisc_state if !missing(TOTAL_binary)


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
local treats   lmr_liber pmr_liber

local ytitle1 "Business confidence"
local ytitle2 "Consumer confidence"
local ttitle1 "LMR"
local ttitle2 "PMR"


// Loop: State-dependent AIPW-LPs (2 regimes) with 90% + 68% CIs
foreach tr in `treats' {

    local trshort = cond("`tr'"=="lmr_liber","lmr","pmr")
    local otherreform = cond("`tr'"=="lmr_liber","pmr_liber","lmr_liber")

    * Propensity scores
    cap drop pihat0_C pihat0_NC pihatC pihatNC a
    gen byte a = `tr'

    * Consolidation regime (1)
    qui probit `tr' ///
        L(1/1).RGROWTH L(1/1).RYIELD L(1/1).OGAP L(1/1).PDEBT ///
        L(1/1).unemp L(1/1).INFL ///
        L.`tr' L.`otherreform' ///
        i.country_id i.year ///
        if fisc_state==1
    predict double pihat0_C if e(sample), pr
    gen double pihatC = pihat0_C
    replace pihatC = .9 if pihatC>.9 & pihatC<.
    replace pihatC = .1 if pihatC<.1 & pihatC<.

    * Non-consolidation regime (2)
    qui probit `tr' ///
        L(1/1).RGROWTH L(1/1).RYIELD L(1/1).OGAP L(1/1).PDEBT ///
        L(1/1).unemp L(1/1).INFL ///
        L.`tr' L.`otherreform' ///
        i.country_id i.year ///
        if fisc_state==2
    predict double pihat0_NC if e(sample), pr
    gen double pihatNC = pihat0_NC
    replace pihatNC = .9 if pihatNC>.9 & pihatNC<.
    replace pihatNC = .1 if pihatNC<.1 & pihatNC<.

    * AIPW-LPs for two outcomes
    local ivar = 1
    foreach y in `vars' {

        local yshort = cond("`y'"=="BUSINESSCONF","bus","con")

        local cntrls ///
            L(1/1).RGROWTH L(1/1).RYIELD L(1/1).PDEBT L(1/1).OGAP ///
            L(1/1).unemp L(1/1).INFL ///
            L.`otherreform' ///
            L(1/1).`y'

        * Storage: 2 regimes x (b,se,90,68 bands)
        cap drop ///
            bC_`trshort'_`yshort' seC_`trshort'_`yshort' up90C_`trshort'_`yshort' lo90C_`trshort'_`yshort' up68C_`trshort'_`yshort' lo68C_`trshort'_`yshort' ///
            bN_`trshort'_`yshort' seN_`trshort'_`yshort' up90N_`trshort'_`yshort' lo90N_`trshort'_`yshort' up68N_`trshort'_`yshort' lo68N_`trshort'_`yshort'

        qui gen bC_`trshort'_`yshort'     = .
        qui gen seC_`trshort'_`yshort'    = .
        qui gen up90C_`trshort'_`yshort'  = .
        qui gen lo90C_`trshort'_`yshort'  = .
        qui gen up68C_`trshort'_`yshort'  = .
        qui gen lo68C_`trshort'_`yshort'  = .

        qui gen bN_`trshort'_`yshort'     = .
        qui gen seN_`trshort'_`yshort'    = .
        qui gen up90N_`trshort'_`yshort'  = .
        qui gen lo90N_`trshort'_`yshort'  = .
        qui gen up68N_`trshort'_`yshort'  = .
        qui gen lo68N_`trshort'_`yshort'  = .

        forvalues i = 0/`horizon' {

            * cumulative change from t-1 to t+i
            cap drop d`i'_`trshort'_`yshort'
            gen d`i'_`trshort'_`yshort' = (F`i'.`y' - L.`y')

            * CONSOLIDATION regime (1)
            cap drop invwt mu0 mu1 mdiff1 iptw dr1 samp ATE_IPWRA Isq
            gen double invwt = a/pihat0_C + (1-a)/(1-pihat0_C) if fisc_state==1 & pihat0_C<.

            reg d`i'_`trshort'_`yshort' `tr' `cntrls' i.country_id i.year ///
                [pweight=invwt] if fisc_state==1 & pihat0_C<., cluster(country_id)

            gen samp = e(sample)

            predict double mu0 if samp==1 & `tr'==0
            predict double mu1 if samp==1 & `tr'==1
            replace mu0 = mu1 - _b[`tr'] if samp==1 & `tr'==1
            replace mu1 = mu0 + _b[`tr'] if samp==1 & `tr'==0

            gen double mdiff1 = (-(a-pihat0_C)*mu1/pihat0_C) - ((a-pihat0_C)*mu0/(1-pihat0_C)) if samp==1
            gen double iptw   = (2*a-1)*d`i'_`trshort'_`yshort'*invwt if samp==1
            gen double dr1    = iptw + mdiff1 if samp==1

            qui gen byte ATE_IPWRA = 1 if samp==1
            qui reg dr1 ATE_IPWRA if samp==1, nocons cluster(country_id)

            qui replace bC_`trshort'_`yshort' = _b[ATE_IPWRA] if h==`i'

            * robust SE from dr1
            qui sum dr1 if samp==1
            local dr1m = r(mean)
            qui gen double Isq = (dr1-`dr1m')^2 if samp==1
            qui sum Isq if samp==1
            qui replace seC_`trshort'_`yshort' = sqrt(r(mean)/r(N)) if h==`i'

            * CI bands (90% + 68%)
            qui replace up90C_`trshort'_`yshort' = bC_`trshort'_`yshort' + `z90'*seC_`trshort'_`yshort' if h==`i'
            qui replace lo90C_`trshort'_`yshort' = bC_`trshort'_`yshort' - `z90'*seC_`trshort'_`yshort' if h==`i'
            qui replace up68C_`trshort'_`yshort' = bC_`trshort'_`yshort' + `z68'*seC_`trshort'_`yshort' if h==`i'
            qui replace lo68C_`trshort'_`yshort' = bC_`trshort'_`yshort' - `z68'*seC_`trshort'_`yshort' if h==`i'

            capture scalar drop dr1m

            * NON-CONSOLIDATION regime (2)
            cap drop invwt mu0 mu1 mdiff1 iptw dr1 samp ATE_IPWRA Isq
            gen double invwt = a/pihat0_NC + (1-a)/(1-pihat0_NC) if fisc_state==2 & pihat0_NC<.

            reg d`i'_`trshort'_`yshort' `tr' `cntrls' i.country_id i.year ///
                [pweight=invwt] if fisc_state==2 & pihat0_NC<., cluster(country_id)

            gen samp = e(sample)

            predict double mu0 if samp==1 & `tr'==0
            predict double mu1 if samp==1 & `tr'==1
            replace mu0 = mu1 - _b[`tr'] if samp==1 & `tr'==1
            replace mu1 = mu0 + _b[`tr'] if samp==1 & `tr'==0

            gen double mdiff1 = (-(a-pihat0_NC)*mu1/pihat0_NC) - ((a-pihat0_NC)*mu0/(1-pihat0_NC)) if samp==1
            gen double iptw   = (2*a-1)*d`i'_`trshort'_`yshort'*invwt if samp==1
            gen double dr1    = iptw + mdiff1 if samp==1

            qui gen byte ATE_IPWRA = 1 if samp==1
            qui reg dr1 ATE_IPWRA if samp==1, nocons cluster(country_id)

            qui replace bN_`trshort'_`yshort' = _b[ATE_IPWRA] if h==`i'

            * robust SE from dr1
            qui sum dr1 if samp==1
            local dr1m = r(mean)
            qui gen double Isq = (dr1-`dr1m')^2 if samp==1
            qui sum Isq if samp==1
            qui replace seN_`trshort'_`yshort' = sqrt(r(mean)/r(N)) if h==`i'

            * CI bands (90% + 68%)
            qui replace up90N_`trshort'_`yshort' = bN_`trshort'_`yshort' + `z90'*seN_`trshort'_`yshort' if h==`i'
            qui replace lo90N_`trshort'_`yshort' = bN_`trshort'_`yshort' - `z90'*seN_`trshort'_`yshort' if h==`i'
            qui replace up68N_`trshort'_`yshort' = bN_`trshort'_`yshort' + `z68'*seN_`trshort'_`yshort' if h==`i'
            qui replace lo68N_`trshort'_`yshort' = bN_`trshort'_`yshort' - `z68'*seN_`trshort'_`yshort' if h==`i'

            capture scalar drop dr1m
        }

        * Plot: 2 regime-specific AIPW IRFs with 90% + 68% bands
        cap drop zero
        gen zero = 0

        local yttl = cond(`ivar'==1, "`ytitle1'", "`ytitle2'")
        local tttl = cond("`tr'"=="lmr_liber", "`ttitle1'", "`ttitle2'")

        local gname = "a2_`trshort'_`yshort'"

        tw ///
           (rarea up90C_`trshort'_`yshort' lo90C_`trshort'_`yshort' h, fcolor("$mblue%12")  lwidth(none)) ///
           (rarea up68C_`trshort'_`yshort' lo68C_`trshort'_`yshort' h, fcolor("$mblue%35")  lwidth(none)) ///
           (line  bC_`trshort'_`yshort' h, lcolor("$mblue")  lpattern(solid) lwidth(thick)) ///
           (rarea up90N_`trshort'_`yshort' lo90N_`trshort'_`yshort' h, fcolor("gs10%12")     lwidth(none)) ///
           (rarea up68N_`trshort'_`yshort' lo68N_`trshort'_`yshort' h, fcolor("gs10%35")     lwidth(none)) ///
           (line  bN_`trshort'_`yshort' h, lcolor("gs8")     lpattern(dash)  lwidth(thick)) ///
           (line  zero h,      lcolor("$mred") lpattern(solid) lwidth(medthick)) ///
           if h<=`horizon', ///
           title("{bf:`yttl'}" " `tttl'", size(small) col(black) margin(b=2)) ///
           xtitle("Years", size(medsmall)) ///
           ytitle("Level change", margin(r=3) size(medsmall)) ///
           xlabel(0(1)`horizon') ///
           plotregion(color(white)) graphregion(color(white)) ///
           legend(order(3 "Consolidation" 6 "Non-consolidation") cols(1) ring(0) pos(11) ///
                  region(lstyle(none) fcolor(none))) ///
           name("`gname'", replace)

        graph export "$FIGUREDIR/irf_aipw_state2_conf_`tr'_`y'.pdf", ///
            fontface($grfont) replace

        local ivar = `ivar' + 1
    }

    cap drop pihat0_C pihat0_NC pihatC pihatNC a
}


// Plot
graph combine ///
    a2_lmr_bus a2_lmr_con ///
    a2_pmr_bus a2_pmr_con, ///
    cols(2) ///
    ycommon ///
    imargin(2 2 2 2) ///
    graphregion(color(white)) ///
    name("a2_4panel", replace)

graph export "$FIGUREDIR/irf_aipw_state2_conf_4panel_lmr_pmr.png", ///
    width(4000) height(4000) replace
graph save "$FIGUREDIR/irf_aipw_state2_conf_4panel_lmr_pmr.gph", replace
graph export "$FIGUREDIR/irf_aipw_state2_conf_4panel_lmr_pmr.jpg", ///
    as(jpg) quality(100) width(6000) replace
