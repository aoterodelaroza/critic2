set(TESTS
  001_yt_basic             ## yt keyword, basic
  002_yt_options           ## yt keyword, options
  004_yt_plot              ## yt keyword, plotting and output options
  005_bader_basic          ## bader keyword, basic
  006_bader_options        ## bader keyword, options
  008_bader_plot           ## bader keyword, plotting and output options
  009_integrable_basic     ## integrable keyword, basic
  010_integrable_multipole ## integrable keyword, multipole
  011_dis_wnr              ## integrable keyword, dis, with wnr
  012_dis_psink            ## integrable keyword, dis, with psink
  013_dis_wnr_feo          ## integrable keyword, dis, with wnr (spinpol)
  014_dis_psink_feo        ## integrable keyword, dis, with psink (spinpol)
  015_dis_psink_na         ## integrable keyword, dis, with psink (metal)
  016_hirshfeld_grid       ## hirshfeld keyword, using grids
  017_hirshfeld_nogrid_crystal ## hirshfeld keyword, using meshes in a crystal
  018_hirshfeld_nogrid_mol ## hirshfeld keyword, using meshes in a molecule
  019_isosurface           ## isosurface keyword
  020_grid_only            ## only option in YT, BADER
  021_voronoi              ## voronoi keyword, basic
  022_integrable_lap_overlap ## integrable keyword, lap and overlap
  023_integrable_deloc_di3 ## integrable keyword, deloc with di3 (3-center)
  024_hirshfeld_iterative_mol ## hirshfeld iterative, using meshes in a molecule
  025_hirshfeld_iterative_grid ## hirshfeld iterative, using grids with zpsp
  026_integrable_unload    ## integrable keyword, property of an unloaded field
  027_integrable_multipole_bader ## integrable keyword, multipole with bader and isosurface
  028_nnm_attractors       ## yt and bader: far maxima note, attractors after auto
  029_yt_flux_cuo          ## yt: flux with area/distance on a monoclinic grid
  030_yt_fft_reference     ## yt: reference field from a Fourier transform of a grid
  031_bader_discard        ## discarded attractors in bader do not change the other basins
  032_hirshfeld_overlap    ## hirshfeld overlap populations of a field with core, with a list of atoms
  )

runtests(${TESTS})
