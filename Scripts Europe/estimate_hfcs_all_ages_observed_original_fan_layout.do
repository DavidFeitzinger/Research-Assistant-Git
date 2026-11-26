/*
HFCS: observed wealth by age, all available ages

Two complementary profiles for each country and sample:
    Exact_Age_LOWESS: exact reported ages, with no interpolation.
    Binned_LOWESS: five-year age groups, smoothed and interpolated within
                   observed bins only. The open-ended 85+ group is reported
                   separately, not assigned an artificial age midpoint.

Both use repeated HFCS cross-sections. Wealth quartiles are the existing
age-specific categories in the harmonised dataset, not longitudinal groups.
The five imputations are estimated separately and averaged. The PNG figures
follow the four-panel fan layout of the original May 2026 Stata scripts.
Both the Excel workbooks and PNG figures include the 5-95, 10-90, 20-80, 30-70, and 40-60
percentile fan bands wherever those bands have sufficient observations. These describe household dispersion, not confidence
intervals.

The two samples are: all eligible households (inheritance recipients included)
and eligible households with no reported inheritances. There is no parent/child
distinction in this all-ages analysis, and no projections.

Output for each country:
  HFCS/wealth_trajectories/CC/All_Ages_Observed/Exact_Age_LOWESS/
  HFCS/wealth_trajectories/CC/All_Ages_Observed/Binned_LOWESS/
For each of the two methods, each sample writes one XLSX and one PNG:
    all.xlsx / all.png
    no_inheritance.xlsx / no_inheritance.png
Existing ABM outputs are not modified.

Run from the repository root or Scripts Europe. Stata 16+ with a Parquet
reader (native import parquet or community pq) is required.
*/

version 16.0
clear all
set more off
set varabbrev off
set graphics on

* Use short relative paths, to avoid Windows/OneDrive path length problems.
local repo "`c(pwd)'"
local input "`repo'/HFCS/analysis_ready/hfcs_analysis.parquet"
capture confirm file `"`input'"'
if _rc {
    local repo "`c(pwd)'/.."
    local input "`repo'/HFCS/analysis_ready/hfcs_analysis.parquet"
}
capture confirm file `"`input'"'
if _rc {
    di as error "Cannot find HFCS/analysis_ready/hfcs_analysis.parquet."
    exit 601
}
cd `"`repo'"'
local input "HFCS/analysis_ready/hfcs_analysis.parquet"
local root "HFCS/wealth_trajectories"

local min_age_n 20
local min_cell_n 8
local min_resid_n 8
local min_lowess_ages 6
local min_lowess_bins 4
local min_imp 3
local bandwidth .8

local need "country country_raw imputation age_years age_lower net_wealth_real hh_weight eligible_all eligible_no_inheritance wealth_quartile_all wealth_quartile_no_inheritance"
capture noisily import parquet `need' using `"`input'"', clear
if _rc {
    capture which pq
    if _rc {
        di as error "Install pq (ssc install pq) or use StataNow import parquet."
        exit 499
    }
    pq use `need' using `"`input'"', clear
}
keep if country_raw != "E1"
assert inrange(imputation, 1, 5)
compress

tempfile master
save `master', replace
levelsof country, local(countries)
* For a test run, uncomment: local countries "AT IE MT"

* Shared estimator for exact ages and five-year bins.
* It retains only age-quartile points supported by enough actual observations.
capture program drop _hfcs_observed_profile
program define _hfcs_observed_profile
    version 16.0
    syntax, MODE(string) MINRAW(integer) MINCELL(integer) ///
        MINRESID(integer) MINAGES(integer) BW(real)

    if "`mode'" == "Exact" {
        keep age_years net_wealth_real hh_weight wealth_quar
        rename age_years age
    }
    else {
        keep age_lower net_wealth_real hh_weight wealth_quar
        rename age_lower age
        * A 5-year bin's LOWESS x-value is its midpoint.
        replace age = age + 2
    }
    rename net_wealth_real wealth
    drop if missing(age, wealth, hh_weight, wealth_quar) | hh_weight <= 0
    keep if inrange(wealth_quar, 1, 4)
    if _N == 0 exit

    * Trim p1/p99 within age (or within the age bin) before weighted means.
    bysort age: egen long n_age = count(wealth)
    bysort age: egen double p1 = pctile(wealth), p(1)
    bysort age: egen double p99 = pctile(wealth), p(99)
    gen double wealth_trimmed = wealth if n_age >= `minraw' & ///
        inrange(wealth, p1, p99)
    tempfile individual cells
    save `individual', replace
    keep if !missing(wealth_trimmed)
    if _N == 0 {
        clear
        exit
    }

    gen double wealth_times_weight = wealth_trimmed * hh_weight
    collapse (sum) wealth_times_weight hh_weight ///
        (count) n = wealth_trimmed, by(age wealth_quar)
    gen double wealth_graph = wealth_times_weight / hh_weight if ///
        n >= `mincell' & hh_weight > 0
    keep age wealth_quar wealth_graph n
    gen double lp_y = .
    forvalues q = 1/4 {
        quietly count if wealth_quar == `q' & !missing(wealth_graph)
        if r(N) >= `minages' {
            quietly lowess wealth_graph age if wealth_quar == `q' & ///
                !missing(wealth_graph), gen(fitted_q) nograph bwidth(`bw')
            replace lp_y = fitted_q if wealth_quar == `q' & !missing(fitted_q)
            drop fitted_q
        }
    }
    keep if !missing(lp_y)
    if _N == 0 {
        clear
        exit
    }
    save `cells', replace

    use `individual', clear
    merge m:1 age wealth_quar using `cells', keep(match) nogen
    keep if !missing(wealth_trimmed, lp_y)
    if _N == 0 {
        clear
        exit
    }
    gen double resid = wealth_trimmed - lp_y
    bysort wealth_quar: egen long nq = count(resid)
    bysort wealth_quar: egen double p5q = pctile(resid), p(5)
    bysort wealth_quar: egen double p95q = pctile(resid), p(95)
    replace resid = . if nq < 20 | ///
        (!missing(resid) & !inrange(resid, p5q, p95q))
    bysort age wealth_quar: egen long nr = count(resid)
    foreach p in 5 10 20 30 40 {
        local upper = 100 - `p'
        bysort age wealth_quar: egen double rlo`p' = pctile(resid), p(`p')
        bysort age wealth_quar: egen double rhi`p' = pctile(resid), p(`upper')
        gen double lo`p' = lp_y + rlo`p' if nr >= `minresid'
        gen double hi`p' = lp_y + rhi`p' if nr >= `minresid'
    }
    collapse (mean) wealth_graph lp_y n lo5 hi5 lo10 hi10 ///
        lo20 hi20 lo30 hi30 lo40 hi40, by(age wealth_quar)
    rename n n_avg
    keep if !missing(lp_y)
    sort wealth_quar age
end

foreach c of local countries {
    capture mkdir `"`root'/`c'"'
    local basedir "`root'/`c'/All_Ages_Observed"
    capture mkdir `"`basedir'"'
    capture mkdir `"`basedir'/Exact_Age_LOWESS"'
    capture mkdir `"`basedir'/Binned_LOWESS"'

    * The all sample includes households that have received an inheritance.
    * The excluded sample uses the harmonised no-inheritance eligibility flag.
    foreach sample in all no_inheritance {
        local elig "eligible_all"
        local quart "wealth_quartile_all"
        if "`sample'" == "no_inheritance" {
            local elig "eligible_no_inheritance"
            local quart "wealth_quartile_no_inheritance"
        }

        foreach method in Exact Binned {
            local folder "`basedir'/Exact_Age_LOWESS"
            local agevar "age_years"
            local minpoints = `min_lowess_ages'
            if "`method'" == "Binned" {
                local folder "`basedir'/Binned_LOWESS"
                local agevar "age_lower"
                local minpoints = `min_lowess_bins'
            }
            use `master', clear
            keep if country == "`c'" & `elig' == 1 & ///
                !missing(net_wealth_real, hh_weight, `quart', `agevar') & ///
                hh_weight > 0 & inrange(`quart', 1, 4)
            if "`method'" == "Exact" {
                keep if inrange(age_years, 0, 120)
            }
            else {
                * Do not model the 85+ open-ended group as a five-year bin.
                keep if inrange(age_lower, 0, 80) & mod(age_lower, 5) == 0
            }
            gen byte wealth_quar = `quart'
            quietly count if imputation == 1
            local households = r(N)
            if _N == 0 {
                di as text "SKIP `c' / `sample' / `method': no eligible observations"
                continue
            }
            tempfile selected
            save `selected', replace
            local useful ""
            forvalues m = 1/5 {
                use `selected', clear
                keep if imputation == `m'
                if _N == 0 continue
                quietly _hfcs_observed_profile, mode(`method') ///
                    minraw(`min_age_n') mincell(`min_cell_n') ///
                    minresid(`min_resid_n') minages(`minpoints') ///
                    bw(`bandwidth')
                if _N == 0 continue
                gen byte imputation = `m'
                tempfile fit`m'
                save `fit`m'', replace
                local useful "`useful' `m'"
            }
            if "`useful'" == "" {
                di as text "SKIP `c' / `sample' / `method': no supported LOWESS curves"
                continue
            }

            local first = 1
            foreach m of local useful {
                if `first' {
                    use `fit`m'', clear
                    local first = 0
                }
                else append using `fit`m''
            }
            foreach band in lo5 hi5 lo10 hi10 lo20 hi20 lo30 hi30 lo40 hi40 {
                bysort age wealth_quar: egen byte n_`band' = count(`band')
            }
            collapse (mean) wealth_graph lp_y n_avg lo5 hi5 lo10 hi10 ///
                lo20 hi20 lo30 hi30 lo40 hi40 ///
                (count) n_imp = lp_y ///
                (max) n_lo5 n_hi5 n_lo10 n_hi10 n_lo20 n_hi20 ///
                n_lo30 n_hi30 n_lo40 n_hi40, by(age wealth_quar)
            keep if n_imp >= `min_imp' & !missing(lp_y)
            foreach band in lo5 hi5 lo10 hi10 lo20 hi20 lo30 hi30 lo40 hi40 {
                replace `band' = . if n_`band' < `min_imp'
                drop n_`band'
            }
            quietly levelsof wealth_quar, local(qavail)
            local nq : word count `qavail'
            if `nq' != 4 {
                di as text "SKIP `c' / `sample' / `method': only `nq' quartiles"
                continue
            }

            * Do not extrapolate any age or fan-band values.
            * The binned workbook also contains the original five-year points.
            tempfile supported
            save `supported', replace
            if "`method'" == "Binned" {
                quietly summarize age, meanonly
                local minage = r(min) - 2
                local maxage = r(max) + 2
                tempfile fullages
                clear
                set obs `=`maxage' - `minage' + 1'
                gen int age = `minage' + _n - 1
                save `fullages', replace
                clear
                set obs 4
                gen byte wealth_quar = _n
                cross using `fullages'
                merge 1:1 wealth_quar age using `supported', keep(master match) nogen
                sort wealth_quar age
                gen byte observed_midpoint = !missing(n_imp)
                local vars "lp_y lo5 hi5 lo10 hi10 lo20 hi20 lo30 hi30 lo40 hi40"
                foreach v of local vars {
                    by wealth_quar: ipolate `v' age, gen(interp_`v')
                    replace `v' = interp_`v' if missing(`v')
                    drop interp_`v'
                    * The two edge years belong to the same observed endpoint bin.
                    forvalues q = 1/4 {
                        quietly summarize age if wealth_quar == `q' & !missing(`v'), meanonly
                        if r(N) == 0 continue
                        local low = r(min)
                        local high = r(max)
                        quietly summarize `v' if wealth_quar == `q' & age == `low', meanonly
                        local ylow = r(mean)
                        quietly summarize `v' if wealth_quar == `q' & age == `high', meanonly
                        local yhigh = r(mean)
                        replace `v' = `ylow' if wealth_quar == `q' & ///
                            inrange(age, `low' - 2, `low' - 1)
                        replace `v' = `yhigh' if wealth_quar == `q' & ///
                            inrange(age, `high' + 1, `high' + 2)
                    }
                }
                keep if !missing(lp_y)
                gen byte interpolated = !observed_midpoint
                drop observed_midpoint
            }

            if "`method'" == "Exact" gen byte interpolated = 0

            * Ensure percentile bands remain ordered after interpolation.
            local inner 40
            foreach p in 30 20 10 5 {
                replace lo`p' = min(lo`p', lo`inner') if !missing(lo`p', lo`inner')
                replace hi`p' = max(hi`p', hi`inner') if !missing(hi`p', hi`inner')
                local inner `p'
            }
            gen byte extrapolated = 0
            gen str13 quartile_label = ""
            replace quartile_label = "1st Quartile" if wealth_quar == 1
            replace quartile_label = "2nd Quartile" if wealth_quar == 2
            replace quartile_label = "3rd Quartile" if wealth_quar == 3
            replace quartile_label = "4th Quartile" if wealth_quar == 4
            sort age wealth_quar

            local book `"`folder'/`sample'.xlsx"'
            export excel quartile_label wealth_quar age lp_y lo5 hi5 ///
                lo10 hi10 lo20 hi20 lo30 hi30 lo40 hi40 ///
                extrapolated interpolated n_avg n_imp using `"`book'"', ///
                sheet("Sheet1") firstrow(variables) replace

            if "`method'" == "Binned" {
                preserve
                use `supported', clear
                rename age age_bin_midpoint
                sort wealth_quar age_bin_midpoint
                export excel wealth_quar age_bin_midpoint wealth_graph lp_y ///
                    n_avg n_imp lo5 hi5 lo10 hi10 lo20 hi20 lo30 hi30 ///
                    lo40 hi40 using `"`book'"', sheet("Bin_support") ///
                    firstrow(variables) sheetmodify
                restore

                * The open-ended 85+ group is descriptive, not used in LOWESS.
                preserve
                use `master', clear
                keep if country == "`c'" & `elig' == 1 & age_lower == 85 & ///
                    !missing(net_wealth_real, hh_weight, `quart') & ///
                    hh_weight > 0 & inrange(`quart', 1, 4)
                if _N > 0 {
                    gen byte wealth_quar = `quart'
                    gen double weighted = net_wealth_real * hh_weight
                    collapse (sum) weighted hh_weight (count) n = net_wealth_real, ///
                        by(imputation wealth_quar)
                    gen double mean_wealth = weighted / hh_weight if n >= `min_cell_n'
                    keep if !missing(mean_wealth)
                    if _N > 0 {
                        collapse (mean) mean_wealth n_avg=n ///
                            (count) n_imp=mean_wealth, by(wealth_quar)
                        keep if n_imp >= `min_imp'
                        if _N > 0 {
                            gen str8 age_group = "85+"
                            export excel age_group wealth_quar mean_wealth n_avg n_imp ///
                                using `"`book'"', sheet("Age85plus") ///
                                firstrow(variables) sheetmodify
                        }
                    }
                }
                restore
            }

            * Match the original May 2026 fan plots: four quartiles, 2 x 2.
            * The outer 5-95 band is lightest; the inner 40-60 band darkest.
            * There is no extrapolated layer in these observed-age figures.
            forvalues q = 1/4 {
                if `q' == 1 local col blue
                if `q' == 2 local col red
                if `q' == 3 local col green
                if `q' == 4 local col orange

                if `q' == 1 local ttl "Low: 1st Quartile"
                if `q' == 2 local ttl "Low-Middle: 2nd Quartile"
                if `q' == 3 local ttl "High-Middle: 3rd Quartile"
                if `q' == 4 local ttl "High: 4th Quartile"

                quietly count if wealth_quar == `q' & !missing(lo5, hi5)
                if r(N) < 2 {
                    di as text "Note: `c' / `sample' / `method', Q`q': insufficient data for outer percentile band"
                }

                twoway ///
                    (rarea lo5  hi5  age if wealth_quar==`q', sort color(`col'%12) lwidth(none)) ///
                    (rarea lo10 hi10 age if wealth_quar==`q', sort color(`col'%15) lwidth(none)) ///
                    (rarea lo20 hi20 age if wealth_quar==`q', sort color(`col'%20) lwidth(none)) ///
                    (rarea lo30 hi30 age if wealth_quar==`q', sort color(`col'%25) lwidth(none)) ///
                    (rarea lo40 hi40 age if wealth_quar==`q', sort color(`col'%30) lwidth(none)) ///
                    (line lp_y age if wealth_quar==`q', sort lcolor(`col') lwidth(medthick)), ///
                    ytitle("Net wealth") xtitle("Age") ///
                    title("`ttl'") legend(off) ///
                    name(ag`q', replace)
            }
            graph combine ag1 ag2 ag3 ag4, cols(2) ///
                name(ages_all, replace)
            graph export `"`folder'/`sample'.png"', name(ages_all) ///
                width(1800) replace
            graph drop ag1 ag2 ag3 ag4 ages_all
            di as result "OK `c' / `sample' / `method': `households' households (imputation 1)"
        }
    }
}
di as result "Completed. All-ages profiles (all and no_inheritance) saved in country/All_Ages_Observed/."
