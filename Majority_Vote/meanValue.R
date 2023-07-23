

Results_list=list()
for (dataset_i in c(1:23)) {
  #dataset_i=11
  input_path='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP1A2/Small/base_test_results_dataset_'
  # input_path='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Final/base_train_results_dataset_'
  # input_path='/home/souzounis/R_workplace/PhD_Tasks/QSAR_models/Interaction_Fingerprints/search_results/CYP3A4/Final/base_test_results_dataset_'
  my_path=input_path
  data_path=paste0(my_path,dataset_i,'.txt')
  
  try(results_table<-read.table(data_path),silent = T)
  
  mean_table=apply(results_table, 1, mean)
  
  Results_list[dataset_i]=list(mean_table)
  names(Results_list)[dataset_i]=paste0('dataset_',dataset_i)
  
}

