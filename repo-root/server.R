function(input, output, session) {
  eng <- mod_mle_engine_server("mle", dat0)
  mod_eda_diag1_server("eda", dat0, eng)
  mod_surface_diag2_server("surf", eng)
}
