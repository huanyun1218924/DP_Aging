* Estimate life expectancy for AMED diet *
set more off 
clear
cd "~/data"
use "mortality_test.dta", clear 
count

xtile amed_pctile = amed_av, nq(10)
stset currentage, failure(dead_all == 1) enter(ageyr)  
stpm2 i.amed_pctile , df(4) scale(hazard) eform nolog   
preserve
clear
tempfile res1_2
save `res1_2', emptyok replace
restore
timer clear 1

foreach i  of num 45(1)100 {
		timer on 1
		preserve
		gen t`i'= `i' in 1/100  
		range tt`i' `i' 100 100
		
predictnl mm`i'=[predict(surv timevar(tt`i') at(amed_pctile 10))/predict(surv timevar(t`i') at(amed_pctile 10))]-[predict(surv timevar(tt`i') at(amed_pctile 1))/predict(surv timevar(t`i') at(amed_pctile 1))], ci(mm_lci`i' mm_uci`i') level(95)
				    	                                                                
		integ mm`i' tt`i'
	        scalar area_mm`i' = r(integral)
				    	                                                                
		integ mm_lci`i' tt`i'
	        scalar area_mm_lci`i' = r(integral)
				    	                                                                
		integ mm_uci`i' tt`i'
	        scalar area_mm_uci`i' = r(integral)
				    	                                                                
		clear
		set obs 1
		gen cond = `i'
		gen erl_mm = area_mm`i'
		gen erl_mm_lci = area_mm_lci`i'
		gen erl_mm_uci = area_mm_uci`i'
		append using `res1_2'
		save `res1_2', replace
		restore
		timer off 1
		} 
		
timer list 1    
use `res1_2', clear
save "res1_2.dta", replace

* Estimate life expectancy for AHEI diet *
set more off 
clear
cd "~/data"
use "mortality_all.dta", clear 
count

xtile ahei_pctile = ahei_av, nq(10)
stset currentage, failure(dead_all == 1) enter(ageyr)  
stpm2 i.ahei_pctile , df(4) scale(hazard) eform nolog   
preserve
clear
tempfile res2
save `res2', emptyok replace
restore
timer clear 1

foreach i  of num 45(1)100 {
		timer on 1
		preserve
		gen t`i'= `i' in 1/100  
		range tt`i' `i' 100 100
		
predictnl mm`i'=[predict(surv timevar(tt`i') at(ahei_pctile 10))/predict(surv timevar(t`i') at(ahei_pctile 10))]-[predict(surv timevar(tt`i') at(ahei_pctile 1))/predict(surv timevar(t`i') at(ahei_pctile 1))], ci(mm_lci`i' mm_uci`i') level(95)
				    	                                                                
		integ mm`i' tt`i'
	        scalar area_mm`i' = r(integral)
				    	                                                                
		integ mm_lci`i' tt`i'
	        scalar area_mm_lci`i' = r(integral)
				    	                                                                
		integ mm_uci`i' tt`i'
	        scalar area_mm_uci`i' = r(integral)
				    	                                                                
		clear
		set obs 1
		gen cond = `i'
		gen erl_mm = area_mm`i'
		gen erl_mm_lci = area_mm_lci`i'
		gen erl_mm_uci = area_mm_uci`i'
		append using `res2'
		save `res2', replace
		restore
		timer off 1
		} 
		
timer list 1    
use `res2', clear
save "res2.dta", replace

* Estimate life expectancy for DASH diet *
set more off 
clear
cd "~/data"
use "mortality_all.dta", clear 
count

xtile dash_pctile = dash_av, nq(10)
stset currentage, failure(dead_all == 1) enter(ageyr)  
stpm2 i.dash_pctile , df(4) scale(hazard) eform nolog   
preserve
clear
tempfile res3
save `res3', emptyok replace
restore
timer clear 1

foreach i  of num 45(1)100 {
		timer on 1
		preserve
		gen t`i'= `i' in 1/100  
		range tt`i' `i' 100 100
		
predictnl mm`i'=[predict(surv timevar(tt`i') at(dash_pctile 10))/predict(surv timevar(t`i') at(dash_pctile 10))]-[predict(surv timevar(tt`i') at(dash_pctile 1))/predict(surv timevar(t`i') at(dash_pctile 1))], ci(mm_lci`i' mm_uci`i') level(95)
				    	                                                                
		integ mm`i' tt`i'
	        scalar area_mm`i' = r(integral)
				    	                                                                
		integ mm_lci`i' tt`i'
	        scalar area_mm_lci`i' = r(integral)
				    	                                                                
		integ mm_uci`i' tt`i'
	        scalar area_mm_uci`i' = r(integral)
				    	                                                                
		clear
		set obs 1
		gen cond = `i'
		gen erl_mm = area_mm`i'
		gen erl_mm_lci = area_mm_lci`i'
		gen erl_mm_uci = area_mm_uci`i'
		append using `res3'
		save `res3', replace
		restore
		timer off 1
		} 
		
timer list 1    
use `res3', clear
save "res3.dta", replace

* Estimate life expectancy for hPDI diet *
set more off 
clear
cd "~/data"
use "mortality_all.dta", clear 
count

xtile hpdi_pctile = hpdi_av, nq(10)
stset currentage, failure(dead_all == 1) enter(ageyr)  
stpm2 i.hpdi_pctile , df(4) scale(hazard) eform nolog   
preserve
clear
tempfile res4
save `res4', emptyok replace
restore
timer clear 1

foreach i  of num 45(1)100 {
		timer on 1
		preserve
		gen t`i'= `i' in 1/100  
		range tt`i' `i' 100 100
		
predictnl mm`i'=[predict(surv timevar(tt`i') at(hpdi_pctile 10))/predict(surv timevar(t`i') at(hpdi_pctile 10))]-[predict(surv timevar(tt`i') at(hpdi_pctile 1))/predict(surv timevar(t`i') at(hpdi_pctile 1))], ci(mm_lci`i' mm_uci`i') level(95)
				    	                                                                
		integ mm`i' tt`i'
	        scalar area_mm`i' = r(integral)
				    	                                                                
		integ mm_lci`i' tt`i'
	        scalar area_mm_lci`i' = r(integral)
				    	                                                                
		integ mm_uci`i' tt`i'
	        scalar area_mm_uci`i' = r(integral)
				    	                                                                
		clear
		set obs 1
		gen cond = `i'
		gen erl_mm = area_mm`i'
		gen erl_mm_lci = area_mm_lci`i'
		gen erl_mm_uci = area_mm_uci`i'
		append using `res4'
		save `res4', replace
		restore
		timer off 1
		} 
		
timer list 1    
use `res4', clear
save "res4.dta", replace

* Estimate life expectancy for EDIP diet *
set more off 
clear
cd "~/data"
use "mortality_all.dta", clear 
count

xtile edip_pctile = edip_av, nq(10)
stset currentage, failure(dead_all == 1) enter(ageyr)  
stpm2 i.edip_pctile , df(4) scale(hazard) eform nolog   
preserve
clear
tempfile res5
save `res5', emptyok replace
restore
timer clear 1

foreach i  of num 45(1)100 {
		timer on 1
		preserve
		gen t`i'= `i' in 1/100  
		range tt`i' `i' 100 100
		
predictnl mm`i'=[predict(surv timevar(tt`i') at(edip_pctile 10))/predict(surv timevar(t`i') at(edip_pctile 10))]-[predict(surv timevar(tt`i') at(edip_pctile 1))/predict(surv timevar(t`i') at(edip_pctile 1))], ci(mm_lci`i' mm_uci`i') level(95)
				    	                                                                
		integ mm`i' tt`i'
	        scalar area_mm`i' = r(integral)
				    	                                                                
		integ mm_lci`i' tt`i'
	        scalar area_mm_lci`i' = r(integral)
				    	                                                                
		integ mm_uci`i' tt`i'
	        scalar area_mm_uci`i' = r(integral)
				    	                                                                
		clear
		set obs 1
		gen cond = `i'
		gen erl_mm = area_mm`i'
		gen erl_mm_lci = area_mm_lci`i'
		gen erl_mm_uci = area_mm_uci`i'
		append using `res5'
		save `res5', replace
		restore
		timer off 1
		} 
		
timer list 1    
use `res5', clear
save "res5.dta", replace

* Estimate life expectancy for EDIH diet *
set more off 
clear
cd "~/data"
use "mortality_all.dta", clear 
count

xtile edih_pctile = edih_av, nq(10)
stset currentage, failure(dead_all == 1) enter(ageyr)  
stpm2 i.edih_pctile , df(4) scale(hazard) eform nolog   
preserve
clear
tempfile res6
save `res6', emptyok replace
restore
timer clear 1

foreach i  of num 45(1)100 {
		timer on 1
		preserve
		gen t`i'= `i' in 1/100  
		range tt`i' `i' 100 100
		
predictnl mm`i'=[predict(surv timevar(tt`i') at(edih_pctile 10))/predict(surv timevar(t`i') at(edih_pctile 10))]-[predict(surv timevar(tt`i') at(edih_pctile 1))/predict(surv timevar(t`i') at(edih_pctile 1))], ci(mm_lci`i' mm_uci`i') level(95)
				    	                                                                
		integ mm`i' tt`i'
	        scalar area_mm`i' = r(integral)
				    	                                                                
		integ mm_lci`i' tt`i'
	        scalar area_mm_lci`i' = r(integral)
				    	                                                                
		integ mm_uci`i' tt`i'
	        scalar area_mm_uci`i' = r(integral)
				    	                                                                
		clear
		set obs 1
		gen cond = `i'
		gen erl_mm = area_mm`i'
		gen erl_mm_lci = area_mm_lci`i'
		gen erl_mm_uci = area_mm_uci`i'
		append using `res6'
		save `res6', replace
		restore
		timer off 1
		} 
		
timer list 1    
use `res6', clear
save "res6.dta", replace

* Estimate life expectancy for AMED signature *
set more off 
clear
cd "~/data"
use "mortality_all.dta", clear 
count

xtile amed_pctile = amed2, nq(10)
stset currentage, failure(dead_all == 1) enter(ageyr)  
stpm2 i.amed_pctile , df(4) scale(hazard) eform nolog   
preserve
clear
tempfile res7
save `res7', emptyok replace
restore
timer clear 1

foreach i  of num 45(1)100 {
		timer on 1
		preserve
		gen t`i'= `i' in 1/100  
		range tt`i' `i' 100 100
		
predictnl mm`i'=[predict(surv timevar(tt`i') at(amed_pctile 10))/predict(surv timevar(t`i') at(amed_pctile 10))]-[predict(surv timevar(tt`i') at(amed_pctile 1))/predict(surv timevar(t`i') at(amed_pctile 1))], ci(mm_lci`i' mm_uci`i') level(95)
				    	                                                                
		integ mm`i' tt`i'
	        scalar area_mm`i' = r(integral)
				    	                                                                
		integ mm_lci`i' tt`i'
	        scalar area_mm_lci`i' = r(integral)
				    	                                                                
		integ mm_uci`i' tt`i'
	        scalar area_mm_uci`i' = r(integral)
				    	                                                                
		clear
		set obs 1
		gen cond = `i'
		gen erl_mm = area_mm`i'
		gen erl_mm_lci = area_mm_lci`i'
		gen erl_mm_uci = area_mm_uci`i'
		append using `res7'
		save `res7', replace
		restore
		timer off 1
		} 
		
timer list 1    
use `res7', clear
save "res7.dta", replace

* Estimate life expectancy for AHEI signature *
set more off 
clear
cd "~/data"
use "mortality_all.dta", clear 
count

xtile ahei_pctile = ahei2, nq(10)
stset currentage, failure(dead_all == 1) enter(ageyr)  
stpm2 i.ahei_pctile , df(4) scale(hazard) eform nolog   
preserve
clear
tempfile res8
save `res8', emptyok replace
restore
timer clear 1

foreach i  of num 45(1)100 {
		timer on 1
		preserve
		gen t`i'= `i' in 1/100  
		range tt`i' `i' 100 100
		
predictnl mm`i'=[predict(surv timevar(tt`i') at(ahei_pctile 10))/predict(surv timevar(t`i') at(ahei_pctile 10))]-[predict(surv timevar(tt`i') at(ahei_pctile 1))/predict(surv timevar(t`i') at(ahei_pctile 1))], ci(mm_lci`i' mm_uci`i') level(95)
				    	                                                                
		integ mm`i' tt`i'
	        scalar area_mm`i' = r(integral)
				    	                                                                
		integ mm_lci`i' tt`i'
	        scalar area_mm_lci`i' = r(integral)
				    	                                                                
		integ mm_uci`i' tt`i'
	        scalar area_mm_uci`i' = r(integral)
				    	                                                                
		clear
		set obs 1
		gen cond = `i'
		gen erl_mm = area_mm`i'
		gen erl_mm_lci = area_mm_lci`i'
		gen erl_mm_uci = area_mm_uci`i'
		append using `res8'
		save `res8', replace
		restore
		timer off 1
		} 
		
timer list 1    
use `res8', clear
save "res8.dta", replace

* Estimate life expectancy for DASH signature *
set more off 
clear
cd "~/data"
use "mortality_all.dta", clear 
count

xtile dash_pctile = dash2, nq(10)
stset currentage, failure(dead_all == 1) enter(ageyr)  
stpm2 i.dash_pctile , df(4) scale(hazard) eform nolog   
preserve
clear
tempfile res9
save `res9', emptyok replace
restore
timer clear 1

foreach i  of num 45(1)100 {
		timer on 1
		preserve
		gen t`i'= `i' in 1/100  
		range tt`i' `i' 100 100
		
predictnl mm`i'=[predict(surv timevar(tt`i') at(dash_pctile 10))/predict(surv timevar(t`i') at(dash_pctile 10))]-[predict(surv timevar(tt`i') at(dash_pctile 1))/predict(surv timevar(t`i') at(dash_pctile 1))], ci(mm_lci`i' mm_uci`i') level(95)
				    	                                                                
		integ mm`i' tt`i'
	        scalar area_mm`i' = r(integral)
				    	                                                                
		integ mm_lci`i' tt`i'
	        scalar area_mm_lci`i' = r(integral)
				    	                                                                
		integ mm_uci`i' tt`i'
	        scalar area_mm_uci`i' = r(integral)
				    	                                                                
		clear
		set obs 1
		gen cond = `i'
		gen erl_mm = area_mm`i'
		gen erl_mm_lci = area_mm_lci`i'
		gen erl_mm_uci = area_mm_uci`i'
		append using `res9'
		save `res9', replace
		restore
		timer off 1
		} 
		
timer list 1    
use `res9', clear
save "res9.dta", replace

* Estimate life expectancy for hPDI signature *
set more off 
clear
cd "~/data"
use "mortality_all.dta", clear 
count

xtile hpdi_pctile = hpdi2, nq(10)
stset currentage, failure(dead_all == 1) enter(ageyr)  
stpm2 i.hpdi_pctile , df(4) scale(hazard) eform nolog   
preserve
clear
tempfile res10
save `res10', emptyok replace
restore
timer clear 1

foreach i  of num 45(1)100 {
		timer on 1
		preserve
		gen t`i'= `i' in 1/100  
		range tt`i' `i' 100 100
		
predictnl mm`i'=[predict(surv timevar(tt`i') at(hpdi_pctile 10))/predict(surv timevar(t`i') at(hpdi_pctile 10))]-[predict(surv timevar(tt`i') at(hpdi_pctile 1))/predict(surv timevar(t`i') at(hpdi_pctile 1))], ci(mm_lci`i' mm_uci`i') level(95)
				    	                                                                
		integ mm`i' tt`i'
	        scalar area_mm`i' = r(integral)
				    	                                                                
		integ mm_lci`i' tt`i'
	        scalar area_mm_lci`i' = r(integral)
				    	                                                                
		integ mm_uci`i' tt`i'
	        scalar area_mm_uci`i' = r(integral)
				    	                                                                
		clear
		set obs 1
		gen cond = `i'
		gen erl_mm = area_mm`i'
		gen erl_mm_lci = area_mm_lci`i'
		gen erl_mm_uci = area_mm_uci`i'
		append using `res10'
		save `res10', replace
		restore
		timer off 1
		} 
		
timer list 1    
use `res10', clear
save "res10.dta", replace

* Estimate life expectancy for EDIP signature *
set more off 
clear
cd "~/data"
use "mortality_all.dta", clear 
count

xtile edip_pctile = edip2, nq(10)
stset currentage, failure(dead_all == 1) enter(ageyr)  
stpm2 i.edip_pctile , df(4) scale(hazard) eform nolog   
preserve
clear
tempfile res11
save `res11', emptyok replace
restore
timer clear 1

foreach i  of num 45(1)100 {
		timer on 1
		preserve
		gen t`i'= `i' in 1/100  
		range tt`i' `i' 100 100
		
predictnl mm`i'=[predict(surv timevar(tt`i') at(edip_pctile 10))/predict(surv timevar(t`i') at(edip_pctile 10))]-[predict(surv timevar(tt`i') at(edip_pctile 1))/predict(surv timevar(t`i') at(edip_pctile 1))], ci(mm_lci`i' mm_uci`i') level(95)
				    	                                                                
		integ mm`i' tt`i'
	        scalar area_mm`i' = r(integral)
				    	                                                                
		integ mm_lci`i' tt`i'
	        scalar area_mm_lci`i' = r(integral)
				    	                                                                
		integ mm_uci`i' tt`i'
	        scalar area_mm_uci`i' = r(integral)
				    	                                                                
		clear
		set obs 1
		gen cond = `i'
		gen erl_mm = area_mm`i'
		gen erl_mm_lci = area_mm_lci`i'
		gen erl_mm_uci = area_mm_uci`i'
		append using `res11'
		save `res11', replace
		restore
		timer off 1
		} 
		
timer list 1    
use `res11', clear
save "res11.dta", replace

* Estimate life expectancy for EDIH signature *
set more off 
clear
cd "~/data"
use "mortality_all.dta", clear 
count

xtile edih_pctile = edih2, nq(10)
stset currentage, failure(dead_all == 1) enter(ageyr)  
stpm2 i.edih_pctile , df(4) scale(hazard) eform nolog   
preserve
clear
tempfile res12
save `res12', emptyok replace
restore
timer clear 1

foreach i  of num 45(1)100 {
		timer on 1
		preserve
		gen t`i'= `i' in 1/100  
		range tt`i' `i' 100 100
		
predictnl mm`i'=[predict(surv timevar(tt`i') at(edih_pctile 10))/predict(surv timevar(t`i') at(edih_pctile 10))]-[predict(surv timevar(tt`i') at(edih_pctile 1))/predict(surv timevar(t`i') at(edih_pctile 1))], ci(mm_lci`i' mm_uci`i') level(95)
				    	                                                                
		integ mm`i' tt`i'
	        scalar area_mm`i' = r(integral)
				    	                                                                
		integ mm_lci`i' tt`i'
	        scalar area_mm_lci`i' = r(integral)
				    	                                                                
		integ mm_uci`i' tt`i'
	        scalar area_mm_uci`i' = r(integral)
				    	                                                                
		clear
		set obs 1
		gen cond = `i'
		gen erl_mm = area_mm`i'
		gen erl_mm_lci = area_mm_lci`i'
		gen erl_mm_uci = area_mm_uci`i'
		append using `res12'
		save `res12', replace
		restore
		timer off 1
		} 
		
timer list 1    
use `res12', clear
save "res12.dta", replace

use "res1.dta", clear
merge 1:1 cond using "res2.dta"

********************************************************************************
* Plotting *
********************************************************************************
set more off 
clear
cd "~/data"
use "mortality_all.dta", clear 
count

twoway  (rarea erl_mm_lci erl_mm_uci cond, fcolor(orange_red%20) lwidth(none)) (rarea erl_nn_lci erl_nn_uci cond, fcolor(midblue%20) lwidth(none)) (line erl_mm cond, sort lcolor(orange_red) lwidth(medthick)) (line erl_nn cond, sort lcolor(midblue) lwidth(medthick)), legend(order(3 "Moderate PA (10 mins/day brisk walking)" 1 "95% CI" 4 "High PA (22 mins/day brisk walking)" 2 "95% CI") ring(0) cols(2) pos(2) symys(*.5) symxs(*.5) size(2) bm(tiny) lwidth(vvthin) region(color(none))) ylabel(-1(1)12, angle(h) grid gmin gmax) ymtick(##2) xmtick(##1) xlabel(45(5)100, angle(h) grid gmin gmax) ytitle("Years of Life Gained") xtitle("Age, y") graphregion(color(white)) title("Smoking") ysize(4) xsize(4)


********************************************************************************
* Estimate life expectancy at age 45 and 65 *
********************************************************************************
* At the age of 45 *
set more off 
clear
cd "~/data"
use "mortality_all.dta", clear 
count
gen currentage=ageyr+ptime_death/12
stset currentage, failure(dead_all == 1) enter(ageyr)  

range tt45 45 100 100
gen t45 = 45 in 1/100

stpm2 i.smoking , df(4) scale(hazard) eform nolog   

predictnl mm45 = [predict(surv timevar(tt45) at(smoking 1))/predict(surv timevar(t45) at(smoking 1))]-[predict(surv timevar(tt45) at(smoking 2))/predict(surv timevar(t45) at(smoking 2))], ci(mm_lci45 mm_uci45) level(95)
										
integ mm45 tt45  
integ mm_lci45 tt45  
integ mm_uci45 tt45  

range tt65 65 100 100
gen t65 = 65 in 1/100

predictnl mm65 = [predict(surv timevar(tt65) at(smoking 1))/predict(surv timevar(t65) at(smoking 1))]-[predict(surv timevar(tt65) at(smoking 2))/predict(surv timevar(t65) at(smoking 2))],  ci(mm_lci65 mm_uci65) level(95) 								
integ mm65 tt65  
integ mm_lci65 tt65  
integ mm_uci65 tt65

********************************************************************************
* with multiple categories *
********************************************************************************
foreach i  of num 45(1)100 {
		timer on 1
		preserve
		gen t`i'= `i' in 1/100  
		range tt`i' `i' 100 100
		
predictnl mm`i'=[predict(surv timevar(tt`i') at(smoking 1))/predict(surv timevar(t`i') at(smoking 1))]-[predict(surv timevar(tt`i') at(smoking 2))/predict(surv timevar(t`i') at(smoking 2))], ci(mm_lci`i' mm_uci`i') level(95)

predictnl nn`i'=[predict(surv timevar(tt`i') at(smoking 1))/predict(surv timevar(t`i') at(smoking 1))]-[predict(surv timevar(tt`i') at(smoking 3))/predict(surv timevar(t`i') at(smoking 3))], ci(nn_lci`i' nn_uci`i') level(95) 
				    	                                                                
		integ mm`i' tt`i'
	        scalar area_mm`i' = r(integral)
				    	                                                                
		integ mm_lci`i' tt`i'
	        scalar area_mm_lci`i' = r(integral)
				    	                                                                
		integ mm_uci`i' tt`i'
	        scalar area_mm_uci`i' = r(integral)
		
		integ nn`i' tt`i'
	        scalar area_nn`i' = r(integral)
				    	                                                                
		integ nn_lci`i' tt`i'
	        scalar area_nn_lci`i' = r(integral)
				    	                                                                
		integ nn_uci`i' tt`i'
	        scalar area_nn_uci`i' = r(integral)
				    	                                                                
		clear
		set obs 1
		gen cond = `i'
		gen erl_mm = area_mm`i'
		gen erl_mm_lci = area_mm_lci`i'
		gen erl_mm_uci = area_mm_uci`i'
		gen erl_nn = area_nn`i'
		gen erl_nn_lci = area_nn_lci`i'
		gen erl_nn_uci = area_nn_uci`i'
		append using `res'
		save `res', replace
		restore
		timer off 1
		} 
		
timer list 1    
use `res', clear
save "res.dta", replace
