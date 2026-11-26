/*
HFCS wealth trajectories using five-year age bins and LOWESS

Separate specification from the exact-age analysis. It produces the two
ABM inputs, Parent/all and Child/no_inheritance, for each available country.
The analysis uses HFCS repeated cross-sections and separate imputations.

Outputs: HFCS/wealth_trajectories/<country>/Binned_LOWESS/
  Parent_all.xlsx, Parent_all.png
  Child_no_inheritance.xlsx, Child_no_inheritance.png

The first Excel sheet has the same variable names as the original fan export.
The Bin_support sheet records the underlying bin-level estimates and counts.

Run from the repository root or the Scripts Europe folder. Stata 16+ and
StataNow's import parquet or the community pq package are required.
*/

version 16.0
clear all
set more off
set varabbrev off
set graphics on

* Set the project directory and keep output paths short for Windows.
local repo "`c(pwd)'"
local data "`repo'/HFCS/analysis_ready/hfcs_analysis.parquet"
capture confirm file `"`data'"'
if _rc {
    local repo "`c(pwd)'/.."
    local data "`repo'/HFCS/analysis_ready/hfcs_analysis.parquet"
}
capture confirm file `"`data'"'
if _rc {
    di as error "HFCS analysis file not found. Start in the repository or Scripts Europe."
    exit 601
}
cd `"`repo'"'
local data "HFCS/analysis_ready/hfcs_analysis.parquet"
local output "HFCS/wealth_trajectories"

* Minimums apply within each imputation, age bin and wealth quartile.
local min_bin_n 8
local min_resid_n 8
local min_lowess_bins 4
local min_imputations 3
local bandwidth .8
local make_support_sheet 1

local needed "country country_raw imputation age_lower net_wealth_real hh_weight eligible_all eligible_no_inheritance wealth_quartile_all wealth_quartile_no_inheritance"
capture noisily import parquet `needed' using `"`data'"', clear
if _rc {
    capture which pq
    if _rc {
        di as error "No Parquet reader. Install pq (ssc install pq), or use StataNow."
        exit 499
    }
    pq use `needed' using `"`data'"', clear
}
keep if country_raw != "E1"
assert inrange(imputation, 1, 5)
compress

tempfile master
save `master', replace
levelsof country, local(countries)
* For testing, uncomment: local countries "AT MT IE"

* Estimate age-bin means and dispersion separately in each imputation.
capture program drop _hfcs_bin_lowess
program define _hfcs_bin_lowess
    version 16.0
    syntax, MINCELL(integer) MINRESID(integer) MINBINS(integer) BW(real)

    keep age_lower net_wealth_real hh_weight wealth_quar
    rename age_lower age_bin
    rename net_wealth_real wealth
    drop if missing(age_bin, wealth, hh_weight, wealth_quar) | hh_weight <= 0
    keep if inrange(wealth_quar, 1, 4)
    if _N == 0 exit

    * Trim extreme observations within the five-year bin, across quartiles.
    bysort age_bin: egen double p1 = pctile(wealth), p(1)
    bysort age_bin: egen double p99 = pctile(wealth), p(99)
    gen double wealth_trimmed = wealth if inrange(wealth, p1, p99)
    tempfile individual cells
    save `individual', replace

    keep if !missing(wealth_trimmed)
    if _N == 0 {
        clear
        exit
    }
    gen double w_wealth = hh_weight * wealth_trimmed
    collapse (sum) w_wealth hh_weight (count) n = wealth_trimmed, ///
        by(age_bin wealth_quar)
    gen double wealth_graph = w_wealth / hh_weight if n >= `mincell'
    keep age_bin wealth_quar n wealth_graph
    gen double lp_y = .
    gen double age_mid = age_bin + 2
    forvalues q = 1/4 {
        quietly count if wealth_quar == `q' & !missing(wealth_graph)
        if r(N) >= `minbins' {
            quietly lowess wealth_graph age_mid if wealth_quar == `q' & ///
                !missing(wealth_graph), gen(smoothed) nograph bwidth(`bw')
            replace lp_y = smoothed if wealth_quar == `q' & !missing(smoothed)
            drop smoothed
        }
    }
    keep if !missing(lp_y)
    if _N == 0 {
        clear
        exit
    }
    save `cells', replace

    use `individual', clear
    merge m:1 age_bin wealth_quar using `cells', keep(match) nogen
    keep if !missing(wealth_trimmed, lp_y)
    if _N == 0 {
        clear
        exit
    }
    gen double resid = wealth_trimmed - lp_y
    bysort wealth_quar: egen double r5 = pctile(resid), p(5)
    bysort wealth_quar: egen double r95 = pctile(resid), p(95)
    replace resid = . if !inrange(resid, r5, r95)
    bysort age_bin wealth_quar: egen long nr = count(resid)

    foreach p in 5 10 20 30 40 {
        local upper = 100 - `p'
        bysort age_bin wealth_quar: egen double res_lo`p' = pctile(resid), p(`p')
        bysort age_bin wealth_quar: egen double res_hi`p' = pctile(resid), p(`upper')
        gen double lo`p' = lp_y + res_lo`p' if nr >= `minresid'
        gen double hi`p' = lp_y + res_hi`p' if nr >= `minresid'
    }
    collapse (mean) wealth_graph lp_y n lo5 hi5 lo10 hi10 ///
        lo20 hi20 lo30 hi30 lo40 hi40, by(age_mid wealth_quar)
    rename n n_avg
    keep if !missing(lp_y)
    sort wealth_quar age_mid
end

* Main two specifications. No alternatives or duplicate PNG/PDF exports.
foreach c of local countries {
    capture mkdir `"`output'/`c'"'
    local folder `"`output'/`c'/Binned_LOWESS"'
    capture mkdir `"`folder'"'

    foreach spec in Parent_all Child_no_inheritance {
        local elig "eligible_all"
        local quart "wealth_quartile_all"
        local firstbin 50
        local lastbin 80
        local firstage 50
        local endpoint 84
        if "`spec'" == "Child_no_inheritance" {
            local elig "eligible_no_inheritance"
            local quart "wealth_quartile_no_inheritance"
            local firstbin 20
            local lastbin 60
            local firstage 20
            local endpoint 64
        }

        use `master', clear
        keep if country == "`c'" & `elig' == 1 & ///
            inrange(age_lower, `firstbin', `lastbin') & ///
            !missing(net_wealth_real, hh_weight, `quart') & hh_weight > 0 & ///
            inrange(`quart', 1, 4)
        gen byte wealth_quar = `quart'
        quietly count if imputation == 1
        local households = r(N)

        tempfile selected
        save `selected', replace
        local usable_imps ""
        forvalues m = 1/5 {
            use `selected', clear
            keep if imputation == `m'
            if _N == 0 continue
            quietly _hfcs_bin_lowess, mincell(`min_bin_n') ///
                minresid(`min_resid_n') minbins(`min_lowess_bins') bw(`bandwidth')
            if _N == 0 continue
            gen byte imputation = `m'
            tempfile result`m'
            save `result`m'', replace
            local usable_imps "`usable_imps' `m'"
        }
        if "`usable_imps'" == "" {
            di as text "SKIP `c' / `spec': no usable age-bin curves"
            continue
        }

        local first = 1
        foreach m of local usable_imps {
            if `first' {
                use `result`m'', clear
                local first = 0
            }
            else append using `result`m''
        }
        foreach band in lo5 hi5 lo10 hi10 lo20 hi20 lo30 hi30 lo40 hi40 {
            bysort age_mid wealth_quar: egen byte n_`band' = count(`band')
        }
        collapse (mean) wealth_graph lp_y n_avg lo5 hi5 lo10 hi10 ///
            lo20 hi20 lo30 hi30 lo40 hi40 (count) n_imp=lp_y ///
            (max) n_lo5 n_hi5 n_lo10 n_hi10 n_lo20 n_hi20 ///
            n_lo30 n_hi30 n_lo40 n_hi40, by(age_mid wealth_quar)
        keep if n_imp >= `min_imputations' & !missing(lp_y)
        foreach band in lo5 hi5 lo10 hi10 lo20 hi20 lo30 hi30 lo40 hi40 {
            replace `band' = . if n_`band' < `min_imputations'
            drop n_`band'
        }
        quietly levelsof wealth_quar, local(quartiles)
        local n_quartiles : word count `quartiles'
        if `n_quartiles' != 4 {
            di as text "SKIP `c' / `spec': only `n_quartiles' quartile curves"
            continue
        }
        local binpoints = _N
        tempfile bin_support
        save `bin_support', replace

        * Slopes use the final three smoothed age-bin midpoints.
        forvalues q = 1/4 {
            local slope`q' = 0
            quietly summarize age_mid if wealth_quar == `q' & !missing(lp_y), meanonly
            local last_mid`q' = r(max)
            quietly count if wealth_quar == `q' & ///
                inrange(age_mid, `last_mid`q'' - 10, `last_mid`q'') & !missing(lp_y)
            if r(N) >= 3 {
                capture quietly regress lp_y age_mid if wealth_quar == `q' & ///
                    inrange(age_mid, `last_mid`q'' - 10, `last_mid`q'')
                if !_rc local slope`q' = _b[age_mid]
            }
        }

        * One annual value per quartile. Intermediate years are interpolated,
        * not estimated from additional independent observations.
        rename age_mid age
        tempfile observed_bins ages
        save `observed_bins', replace
        clear
        set obs `=101 - `firstage''
        gen int age = `firstage' + _n - 1
        save `ages', replace
        clear
        set obs 4
        gen byte wealth_quar = _n
        cross using `ages'
        merge 1:1 wealth_quar age using `observed_bins', keep(master match) nogen
        sort wealth_quar age

        local series "lp_y lo5 hi5 lo10 hi10 lo20 hi20 lo30 hi30 lo40 hi40"
        foreach v of local series {
            by wealth_quar: ipolate `v' age, gen(int_`v')
            replace `v' = int_`v' if age <= `endpoint' & missing(`v')
            drop int_`v'
            * Hold each boundary bin constant through its five-year interval.
            forvalues q = 1/4 {
                quietly summarize age if wealth_quar == `q' & ///
                    !missing(`v') & age <= `endpoint', meanonly
                if r(N) == 0 continue
                local earliest = r(min)
                local latest = r(max)
                quietly summarize `v' if wealth_quar == `q' & age == `earliest', meanonly
                local leftvalue = r(mean)
                quietly summarize `v' if wealth_quar == `q' & age == `latest', meanonly
                local rightvalue = r(mean)
                replace `v' = `leftvalue' if wealth_quar == `q' & age < `earliest'
                replace `v' = `rightvalue' if wealth_quar == `q' & ///
                    age > `latest' & age <= `endpoint'
            }
        }

        gen byte extrapolated = age > `endpoint'
        forvalues q = 1/4 {
            quietly summarize lp_y if wealth_quar == `q' & age == `endpoint', meanonly
            local anchor = r(mean)
            replace lp_y = `anchor' + `slope`q''*(age - `endpoint') if ///
                wealth_quar == `q' & extrapolated == 1

            * Hold last-observed residual quantile offsets fixed. This avoids
            * crossing percentile bands from independent extrapolations.
            foreach p in 5 10 20 30 40 {
                quietly summarize lo`p' if wealth_quar == `q' & age == `endpoint', meanonly
                if r(N) > 0 {
                    local offset = r(mean) - `anchor'
                    replace lo`p' = lp_y + `offset' if wealth_quar == `q' & extrapolated
                }
                quietly summarize hi`p' if wealth_quar == `q' & age == `endpoint', meanonly
                if r(N) > 0 {
                    local offset = r(mean) - `anchor'
                    replace hi`p' = lp_y + `offset' if wealth_quar == `q' & extrapolated
                }
            }
        }
        * Quantiles must remain nested after interpolation and averaging.
        local inside 40
        foreach p in 30 20 10 5 {
            replace lo`p' = min(lo`p', lo`inside') if !missing(lo`p', lo`inside')
            replace hi`p' = max(hi`p', hi`inside') if !missing(hi`p', hi`inside')
            local inside `p'
        }
        gen str13 quartile_label = ""
        replace quartile_label = "1st Quartile" if wealth_quar == 1
        replace quartile_label = "2nd Quartile" if wealth_quar == 2
        replace quartile_label = "3rd Quartile" if wealth_quar == 3
        replace quartile_label = "4th Quartile" if wealth_quar == 4
        sort age wealth_quar

        * One Excel workbook per specification, with an optional support sheet.
        local filename `"`folder'/`spec'.xlsx"'
        export excel quartile_label wealth_quar age lp_y lo5 hi5 lo10 hi10 ///
            lo20 hi20 lo30 hi30 lo40 hi40 extrapolated using ///
            `"`filename'"', firstrow(variables) sheet("Sheet1") replace
        if `make_support_sheet' {
            preserve
            use `bin_support', clear
            rename age_mid age_bin_midpoint
            sort wealth_quar age_bin_midpoint
            export excel wealth_quar age_bin_midpoint wealth_graph lp_y n_avg n_imp ///
                lo5 hi5 lo10 hi10 lo20 hi20 lo30 hi30 lo40 hi40 using ///
                `"`filename'"', sheet("Bin_support") firstrow(variables) sheetmodify
            restore
        }

        * Four-panel figure, one PNG only. No other graph files are written.
        forvalues q = 1/4 {
            local color navy
            if `q' == 2 local color cranberry
            if `q' == 3 local color forest_green
            if `q' == 4 local color orange_red
            twoway ///
                (rarea hi20 lo20 age if wealth_quar == `q' & !extrapolated, sort fcolor(`color'%17) lcolor(none)) ///
                (rarea hi20 lo20 age if wealth_quar == `q' & extrapolated, sort fcolor(`color'%8) lcolor(none)) ///
                (line lp_y age if wealth_quar == `q' & !extrapolated, sort lcolor(`color') lwidth(medthick)) ///
                (line lp_y age if wealth_quar == `q' & extrapolated, sort lcolor(`color') lpattern(dash) lwidth(medthick)), ///
                title("`c': Quartile `q'", size(medsmall)) legend(off) ///
                xtitle("Age") ytitle("Net wealth (2023 EUR)") ///
                xline(`endpoint', lcolor(gs12) lpattern(dot)) ///
                name(bl`q', replace)
        }
        graph combine bl1 bl2 bl3 bl4, rows(2) cols(2) ///
            name(binned_lowess_all, replace)
        graph export `"`folder'/`spec'.png"', name(binned_lowess_all) ///
            width(1800) replace
        graph drop bl1 bl2 bl3 bl4 binned_lowess_all
        di as result "OK `c' / `spec': `households' households per imputation, `binpoints' age-bin points"
    }
}
di as result "Binned LOWESS complete. Files are under each country/Binned_LOWESS/."
