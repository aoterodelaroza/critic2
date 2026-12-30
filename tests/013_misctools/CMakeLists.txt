set(TESTS
  001_sigmahole    ## sigmahole keyword
  002_stm_current  ## stm, constant current
  003_stm_height   ## stm, constant height
  004_xdm_qe       ## xdm, qe keyword
  005_xdm_postg    ## xdm, postg keyword
  006_xdm_wfn      ## xdm, wavefunction calculation
  007_xdm_grid     ## xdm, grid keyword
  008_makemolsnc   ## makemols for neighcrys
  009_stm_options  ## stm, top/npts/line options
  010_stm_axis     ## stm, vacuum along a, field that is not a grid
  011_stm_adatom   ## stm, adsorbed atom, slab across the cell face
  012_stm_lower    ## stm, lower face of the slab
  013_sigmahole_ecp ## sigmahole, wavefunction with an effective core potential
  )

runtests(${TESTS})
