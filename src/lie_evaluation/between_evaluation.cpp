///////////////////////////////////
// Generates Figure 5


#include "lie/se3.hpp"
#include "mr/stat.hpp"

#include "lie_utils.hpp"

Eigen::MatrixXd threshold_matrix(const Eigen::MatrixXd& mat, double min)
{
  auto new_mat = mat;
  for(int i=0;i<mat.rows();i++)
  {
    for(int j=0;j<mat.cols();j++)
    {
      if(fabs(mat(i, j)) < min )
        //         fabs(mat(i, j)) > max)
      {
        new_mat(i, j) = 0;
      }
    }
  }
  return new_mat;
}

double covariance_error(const Eigen::MatrixXd& Sigma_MC, const Eigen::MatrixXd& Sigma_test)
{
  return sqrt( ( (Sigma_test - Sigma_MC).transpose() * (Sigma_test - Sigma_MC) ).trace() );
}
   

int main()
{
  double PI = 3.14159265359;  
  //  Lie::SE3 T_g1_mu (10, 10, 0, 0.0, 0.0, PI/4.0);//-PI/4.0);
  //  Lie::SE3 T_g2_mu (12, 12, 0, 0.0, 0.0, PI/4.0);//-PI/4.0);
  Lie::SE3 T_g1_mu (3, 3, 0, 0.0, 0.0, PI/4.0);//-PI/4.0);
  Lie::SE3 T_g2_mu (4.5, 4.5, 0, 0.0, 0.0, PI/4.0);//-PI/4.0);    

  Eigen::VectorXd diag(6);
  diag << 0.005, 0.005, 0.00001, 0.00001, 0.00001, 0.006;
  Eigen::MatrixXd cov(12,12);
  cov.block(0,0,6,6) = diag.asDiagonal();
  cov.block(6,6,6,6) = diag.asDiagonal();
  Eigen::VectorXd cross(6);
  //  cross << 0.0045, 0.0045, 0, 0, 0, 0.005;
  //  cross(0, 1) = 0.0005;
  //  cross(1, 0) = 0.0005;
  cross << 0.0005, 0.0005, 0, 0, 0, 0.005;  
  cov.block(0,6,6,6) = cross.asDiagonal();
  cov.block(6,0,6,6) = cross.asDiagonal();
  //  cov = MR::STAT::rand_cov(12);


  auto refs = Lie::make_uncertain_state(std::make_tuple(T_g1_mu, T_g2_mu), cov);
  auto T_g1 = std::get<0>(refs);
  auto T_g2 = std::get<1>(refs);  

  Eigen::VectorXd zero = Eigen::VectorXd::Zero(12);

  int N = 10000;
  Eigen::MatrixXd noise = MR::STAT::sample_mvg(zero, cov, N);

  std::vector<Lie::SE3> samples_g1;
  samples_g1.reserve(N);
  std::vector<Lie::SE3> samples_g2;
  samples_g2.reserve(N);

  std::vector<Lie::SE3> samples_12;
  samples_12.reserve(N);  

  for(int i=0;i<N;i++)
  {
    auto T_g1_sample = Lie::compose(Lie::SE3::Exp(noise.col(i).head<6>()), T_g1_mu);
    auto T_g2_sample = Lie::compose(Lie::SE3::Exp(noise.col(i).tail<6>()), T_g2_mu);    

    samples_g1.push_back(T_g1_sample);
    samples_g2.push_back(T_g2_sample);    

    auto T_12_sample = Lie::between(T_g1_sample, T_g2_sample);
    samples_12.push_back(T_12_sample);
  }

  LieUtils::plot_frame(0, 0, 0);

  plt::rc("text", {{"usetex", "True"}});
  plt::rc("font", {{"size", "18"}});      
  plt::rc("legend", {{"fontsize", "14"}});  
  

  // LieUtils::plot_sigma_error_ellipsoid(T_g1, 3.0, "b.", {{"linewidth", "2"}}, "$\\mathbf{T}_{g1}$ Samples");
  // LieUtils::plot_sigma_error_ellipsoid(T_g2, 3.0, "m.", {{"linewidth", "2"}}, "$\\mathbf{T}_{g2}$ Samples");
  LieUtils::plot_flattened_sigma_error_ellipsoid_5dsphere(T_g1, sqrt(11.34), "violet", {{"linewidth", "2"}, {"alpha", "0.5"}}, "$\\mathbf{T}_{g1}$", 17);//, {{"linewidth", "2"}}, "None");
  LieUtils::plot_flattened_sigma_error_ellipsoid_5dsphere(T_g2, sqrt(11.34), "m", {{"linewidth", "2"}, {"alpha", "0.5"}}, "$\\mathbf{T}_{g2}$", 17);//, {{"linewidth", "2"}});

  LieUtils::plot_se3_elements_2d(samples_g1, "k");
  LieUtils::plot_se3_elements_2d(samples_g2, "k");

  
  

  auto T_g1_indep = Lie::make_uncertain_state(T_g1.mu(), T_g1.marginal_cov());
  auto T_g2_indep = Lie::make_uncertain_state(T_g2.mu(), T_g2.marginal_cov());  

  auto T_12_indep = Lie::between(T_g1_indep, T_g2_indep);
  LieUtils::plot_flattened_sigma_error_ellipsoid_5dsphere(T_12_indep, sqrt(11.34), "c", {{"linewidth", "2"}, {"alpha", "0.5"}}, "$\\mathbf{T}_{12}$ Indep. Rel. Pose", 20, 7);
  
  auto T_12 = Lie::between(T_g1, T_g2);
  LieUtils::plot_flattened_sigma_error_ellipsoid_5dsphere(T_12, sqrt(11.34), "g", {{"linewidth", "2"}, {"alpha", "0.5"}}, "$\\mathbf{T}_{12}$ Joint Rel. Pose", 20, 7);

  LieUtils::plot_se3_elements_2d(samples_12, "k", "Samples");



  
  plt::legend("lower right");
  plt::axis("equal");
  plt::xlabel("x (meters)");
  plt::ylabel("y (meters)");

  // std::cout << "T_g1_mu:\n" << T_g1_mu << "\n";
  // std::cout << "T_g2_mu:\n" << T_g2_mu << "\n";
  // std::cout << "Cov:\n" << cov << "\n";    


  // auto Information = threshold_matrix(T_12.marginal_cov().inverse(), 1e-8);
  
  // double num_valid_samples_99p73perc = 0;
  // double num_valid_samples_68p27perc = 0;
  // for(auto s : samples_12)
  // {
  //   auto error = Lie::compose(s, T_12.mu().inverse());    
  //   auto error_vec = Lie::SE3::Log(error);
  //   auto mahal_dist_squared = error_vec.transpose() * Information * error_vec;

  //   //    std::cout << mahal_dist_squared << "\n";
  //   if(mahal_dist_squared(0) < 20.061901972375509) //p = 0.9973, dof=6 20.061901972375509

  //   {
  //     num_valid_samples_99p73perc++;
  //   }
  //   if(mahal_dist_squared(0) < 7.038515491144959) //p = 0.6827, dof=6 7.038515491144959
  //   {
  //     num_valid_samples_68p27perc++;
  //   }    
  // }


  // double perc_valid_99p73 = num_valid_samples_99p73perc/N*100.0;
  // std::cout << "Percent within 99.73% (3-Sigma) covariance bounds (with correlation): " << perc_valid_99p73 << "\n";
  // double perc_valid_68p27 = num_valid_samples_68p27perc/N*100.0;
  // std::cout << "Percent within 68.27% (1-Sigma) covariance bounds (with correlation): " << perc_valid_68p27 << "\n";  



  // auto Information_indep = threshold_matrix(T_12_indep.marginal_cov().inverse(), 1e-8);
  // num_valid_samples_99p73perc = 0;
  // num_valid_samples_68p27perc = 0;  
  // for(auto s : samples_12)
  // {
  //   auto error = Lie::compose(s, T_12_indep.mu().inverse());    
  //   auto error_vec = Lie::SE3::Log(error);
  //   auto mahal_dist_squared = error_vec.transpose() * Information_indep * error_vec;

  //   //    std::cout << mahal_dist_squared << "\n";
  //   if(mahal_dist_squared(0) < 20.061901972375509) //p = 0.9973, dof=6 20.061901972375509
  //   {
  //     num_valid_samples_99p73perc++;
  //   }
  //   if(mahal_dist_squared(0) < 7.038515491144959) //p = 0.6827, dof=6 7.038515491144959
  //   {
  //     num_valid_samples_68p27perc++;
  //   }        
  // }

  // perc_valid_99p73 = num_valid_samples_99p73perc/N*100.0;
  // std::cout << "Percent within 99.73% (3-Sigma) covariance bounds (w/o correlation): " << perc_valid_99p73 << "\n";
  // perc_valid_68p27 = num_valid_samples_68p27perc/N*100.0;
  // std::cout << "Percent within 68.27% (1-Sigma) covariance bounds (w/o correlation): " << perc_valid_68p27 << "\n";    
  

  // Eigen::MatrixXd all_samples(6, N);
  // int i=0;
  // for(auto s : samples_12)
  // {
  //   auto error = Lie::compose(s, T_12.mu().inverse());
  //   auto error_vec = Lie::SE3::Log(error);
  //   all_samples.col(i) = error_vec;
  //   i++;
  // }

  // Eigen::MatrixXd Sigma_MC = MR::STAT::mvg_cov(all_samples);
    
  // std::cout << "Covariance Error (with correlation): " <<  covariance_error(Sigma_MC, T_12.marginal_cov())
  //           << "\n";
  // std::cout << "Covariance Error (w/o correlation): " <<  covariance_error(Sigma_MC, T_12_indep.marginal_cov())
  //           << "\n";

  // Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(cov);
  // Eigen::VectorXd values = solver.eigenvalues();
  // std::cout << values.transpose();
  
  
  plt::show();
}
