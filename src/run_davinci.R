### command to run on Davinci

# bsub -J "extcontrol_nonlinear" -o %J.out R CMD BATCH run_sim_clustermq_nonlinear.R 


# bsub -J "xgb_linear_1"      -o %J.out R CMD BATCH --no-save "--args linear 1 250"      run_sim_clustermq_xgb_final.R xgb_linear_1.Rout
# bsub -J "xgb_linear_251"    -o %J.out R CMD BATCH --no-save "--args linear 251 500"    run_sim_clustermq_xgb_final.R xgb_linear_251.Rout
# bsub -J "xgb_nonlinear_1"   -o %J.out R CMD BATCH --no-save "--args nonlinear 1 250"   run_sim_clustermq_xgb_final.R xgb_nonlinear_1.Rout
# bsub -J "xgb_nonlinear_251" -o %J.out R CMD BATCH --no-save "--args nonlinear 251 500" run_sim_clustermq_xgb_final.R xgb_nonlinear_251.Rout