# Input examples

Each folder holds the input files of one small simulation, copied from a
workspace kept by an upstream autotest run. `tests/idm_examples.rs` loads
every folder and compares a checksum of what the Rust input loader reads, as
JSON, with the one listed in `expected.txt`; a differing example's JSON is
written to the cargo target folder. Together the examples cover every package type in the autotest
suite and the input styles: array-based and grid period blocks, LAYERED
arrays, OPEN/CLOSE and binary input, time series and time-array series,
observations, and exchanges.

| Folder | Autotest workspace |
| --- | --- |
| api | test_reverse_drain_standard_0 |
| chf_dfw | test_mf6model_0-chf-dfw01_0 |
| chf_evp | test_mf6model_0-chf-evp01_0 |
| chf_zdg | test_mf6model_1-chf-bowl02_0 |
| csub_ts | test_mf6model_2-csub_ibscale_er_0 |
| disu_hfb | test_mf6model_0-disuhfb_0 |
| disv | test_mf6model_0-disv01a_0 |
| evta | test_model_pooch-mf6_test_test001h_evt_array1_0/mf6 |
| gnc | test_gnc_numgnc_match_0 |
| gwe_esl | test_mf6model_0-decay_0 |
| gwe_gwe | test_mf6model_0-good_spec_0 |
| gwe_lke | test_lke_zero_thickness0 |
| gwe_maw | test_mwe_zero_thickness0 |
| gwe_mve | test_mf6model_0-mve-01_0 |
| gwe_sfe | test_sfe_zero_thickness0 |
| gwe_uzf | test_auxmultname0 |
| gwf_gwt_sfr_mvr | test_mf6model_0-buyghbrivmvr0_0 |
| gwf_prt | test_mf6model_1-prtzcvtexg_0 |
| gwf_vsc | test_mf6model_2-vsc08-drnm_0 |
| gwt_dsp | test_mf6model_1-dsp01b_noadv_0 |
| gwt_gwt | test_mf6model_2-adv01c_gwtgwt_0 |
| gwt_ist | test_oc_print_format_no-format-ist_0 |
| gwt_lkt | test_lkt_fmi_success0/transport |
| gwt_mwt | test_mf6model_4-mwtauxper_0 |
| gwt_uzt | test_mf6model_1-uzt_01paux_0 |
| olf_dis2d | test_mf6model_1-olf-swrt2-dis02_0 |
| olf_disv2d | test_mf6model_1-olf-disv2d_0 |
| rcha_tas | test_tas_factor_dnodata0 |
| readarraygrid | test_mf6model_1-agidom02_0 |
