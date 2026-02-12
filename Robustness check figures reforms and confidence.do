clear
set more off

global PATH "/Users/philippheimberger/Desktop/Project ideas/Political economy of fiscal consolidation/R application/poleconfisc"
cd "$PATH"
global FIGUREDIR "$PATH/figures confidence effects"
global DATA      "$PATH/data"
global TABLEDIR  "$PATH/tables"

* graphstyle
grstyle clear
grstyle init
grstyle set grid
global grfont "P052"
graph set window fontface $grfont

global mblue  "0 114 189"
global mred   "217 83 25"

cap program drop run_aipw_conf_robust
program define run_aipw_conf_robust
    version 16.0
	
    */
    syntax, SPECname(string) ///
        [ADDREER(integer 0) DROPOGAP(integer 0) DROPOTHER(integer 0) DROP8099(integer 0)]

    * LP + CI settings
    local horizon = 4

    local CI1 = 0.10   // 90% CI (two-sided)
    local CI2 = 0.32   // ~68% CI (two-sided)
    local z90 = abs(invnormal(`CI1'/2))
    local z68 = abs(invnormal(`CI2'/2))

    * outcomes (confidence)
    local vars     BUSINESSCONF CONSUMERCONF

    * treatments
    local treats   lmr_liber pmr_liber

    * pretty labels
    local ytitle1 "Business confidence"
    local ytitle2 "Consumer confidence"
    local ttitle1 "LMR"
    local ttitle2 "PMR"

    * DATA: read + transform
    use "$DATA/data_poleconfisc_reforms_confidence.dta", clear

    * Restrict sample: 1980–2020
    keep if inrange(year, 1980, 2020)

    * Robustness (iv): exclude 1980–1999 (as implemented below)
    if `drop8099'==1 {
        drop if inrange(year, 1980, 1999)
    }

    encode ccode, gen(country_id)
    sort country_id year
    xtset country_id year, yearly

    * horizon index variables (needed for storage trick)
    cap drop t h
    gen t = _n
    gen h = t - 1

    * Build PS control block (baseline + modifications)
    local PS_BASE ///
        L(1/1).RGROWTH L(1/1).RYIELD L(1/1).OGAP L(1/1).PDEBT ///
        L(1/1).unemp L(1/1).INFL

    * (ii) exclude OGAP
    if `dropogap'==1 {
        local PS_BASE : subinstr local PS_BASE "L(1/1).OGAP " "", all
    }

    * (i) add REER
    if `addreer'==1 {
        local PS_BASE "`PS_BASE' L(1/1).REER"
    }

    * Loop over treatments: PS + AIPW-LP (2 outcomes)
    foreach tr in `treats' {

        * define "other reform" depending on treatment
        local otherreform = cond("`tr'"=="lmr_liber","pmr_liber","lmr_liber")

        * treatment tail controls in PS
        local PS_TRTAIL "L.`tr'"
        * (iii) remove other reform from PS
        if `dropother'==0 {
            local PS_TRTAIL "`PS_TRTAIL' L.`otherreform'"
        }

        * Propensity score (probit)
        capture drop pihat0 pihat
        xi: probit `tr' ///
            `PS_BASE' ///
            `PS_TRTAIL' ///
            i.country_id i.year

        * export probit table for this robustness spec
        outreg2 using "$TABLEDIR/probit_results_confidence_`tr'_`specname'.xls", ///
            excel replace se dec(3) label

        predict pihat0

        * diagnostics truncation (AIPW uses pihat0)
        gen pihat = pihat0
        replace pihat = .9 if pihat>.9 & pihat~=.
        replace pihat = .1 if pihat<.1 & pihat~=.

        sort country_id year
        xtset country_id year

        * Treatment indicator + weights (no truncation)
        capture drop a invwt
        gen a = `tr'
        gen invwt = a/pihat0 + (1-a)/(1-pihat0) if pihat0~=.

        * AIPW local projections – two confidence outcomes
        local ivar = 1
        foreach y in `vars' {

            * outcome controls (baseline)
            local CNTRLS ///
                L(1/1).RGROWTH L(1/1).RYIELD L(1/1).PDEBT L(1/1).OGAP ///
                L(1/1).unemp L(1/1).INFL ///
                L.`otherreform' ///
                L(1/1).`y'

            * (ii) exclude OGAP
            if `dropogap'==1 {
                local CNTRLS : subinstr local CNTRLS "L(1/1).OGAP " "", all
            }

            * (i) add REER
            if `addreer'==1 {
                local CNTRLS "`CNTRLS' L(1/1).REER"
            }

            * (iii) remove other reform control
            if `dropother'==1 {
                local CNTRLS : subinstr local CNTRLS "L.`otherreform' " "", all
            }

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

                * outcome regression, weighted by invwt
                reg d`iname'_`tr'_`y' `tr' `CNTRLS' i.country_id i.year ///
                    [pweight=invwt], cluster(country_id)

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

                * robust SE from dr1 (template)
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

            * plot helper: short graph names (<=32 chars)
            cap drop zero
            gen zero = 0

            local yttl = cond(`ivar'==1, "`ytitle1'", "`ytitle2'")
            local tttl = cond("`tr'"=="lmr_liber", "`ttitle1'", "`ttitle2'")

            local trtag = cond("`tr'"=="lmr_liber","LMR","PMR")
            local ytag  = cond("`y'"=="BUSINESSCONF","BUS","CON")
            local gname = "g_`specname'_`trtag'_`ytag'"

            local spec_lc = lower("`specname'")
            local spec_pretty "`specname'"

            if "`spec_lc'" == "drop1980_1999" {
                local spec_pretty "Drop years 1980-1999"
            }
            else if "`spec_lc'" == "nootherreform" {
                local spec_pretty "Drop other reform control"
            }
            else if "`spec_lc'" == "noogap" {
                local spec_pretty "Drop output gap"
            }
            else if "`spec_lc'" == "addreer" {
                local spec_pretty "Add REER"
            }
            else if "`spec_lc'" == "drop1980_1999" {
                local spec_pretty "Drop years 1980-1999"
            }

            tw ///
               (rarea up90_`tr'_`y' lo90_`tr'_`y' h, fcolor("$mblue%12")  lwidth(none)) ///
               (rarea up68_`tr'_`y' lo68_`tr'_`y' h, fcolor("$mblue%35")  lwidth(none)) ///
               (line  b_`tr'_`y' h, lcolor("$mblue")  lpattern(dash)  lwidth(thick)) ///
               (line  zero h,      lcolor("$mred")   lpattern(solid) lwidth(medthick)) ///
               if h<=`horizon', ///
               title("{bf:`yttl'}" " `tttl' (`spec_pretty')", size(small) col(black) margin(b=2)) ///
               xtitle("Years", size(medsmall)) ///
               ytitle("change in index-points", margin(r=3) size(medsmall)) ///
               xlabel(0(1)`horizon') ///
               plotregion(color(white)) graphregion(color(white)) ///
               legend(off) ///
               name("`gname'", replace)

            * export single IRF
            graph export "$FIGUREDIR/irf_aipw_conf_`specname'_`tr'_`y'.pdf", ///
                fontface($grfont) replace

            local ivar = `ivar' + 1
        }
    }

    * Plot
    graph combine ///
        g_`specname'_LMR_BUS g_`specname'_LMR_CON ///
        g_`specname'_PMR_BUS g_`specname'_PMR_CON, ///
        cols(2) ycommon imargin(2 2 2 2) graphregion(color(white)) ///
        name("g4_`specname'", replace)

    graph export "$FIGUREDIR/irf_aipw_conf_4panel_`specname'.png", ///
        width(4000) height(4000) replace
    graph save   "$FIGUREDIR/irf_aipw_conf_4panel_`specname'.gph", replace
    graph export "$FIGUREDIR/irf_aipw_conf_4panel_`specname'.jpg", ///
        as(jpg) quality(100) width(6000) replace
end


* (i) Add real effective exchange rate (REER)
run_aipw_conf_robust, specname("addREER") addreer(1)

* (ii) Exclude output gap
run_aipw_conf_robust, specname("noOGAP") dropogap(1)

* (iii) Remove alternative reform variable from lagged controls
run_aipw_conf_robust, specname("noOtherReform") dropother(1)

* (iv) Exclude years 1980–1999
run_aipw_conf_robust, specname("drop1980_1999") drop8099(1)
