set(TESTS
  001_molcalc_hf  ## MOLCALC keyword with HF option
  002_molcalc_hf_ecp ## MOLCALC HF refused with an effective core potential
  )

runtests(${TESTS})
