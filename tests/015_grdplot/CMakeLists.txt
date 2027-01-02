set(TESTS
  001_fluxprint_basic  ## fluxprint keyword, basic
  002_fluxprint_opts   ## fluxprint keyword, options
  003_grdvec_crys      ## grdvec, in a crystal
  004_grdvec_mols      ## grdvec, in molecules
  005_nciplot_basic    ## nciplot, basic
  006_nciplot_fragment ## nciplot, fragments
  007_nciplot_mols     ## nciplot, for molecules
  008_prune_distance   ## prune_distance keyword
  009_ode_mode         ## ode_mode keyword
  010_grdvec_nonorth   ## grdvec, plane around the origin with non-orthogonal axes
  011_grdvec_origins   ## grdvec, origins of the paths (cp, orig, check)
  012_grdvec_ring      ## grdvec, ring critical point in the plot plane
  )

runtests(${TESTS})
