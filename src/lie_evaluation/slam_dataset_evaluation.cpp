////////////////////////////////////////
// Generates Figures 10, 11 and Table I


#include "lie/se3.hpp"
#include "lie/coord_change.hpp"

#include "mr/stat.hpp"
#include "mr/ct.hpp"

#include "cereal/cereal.hpp"
#include <cereal/archives/binary.hpp>
#include <cereal/types/list.hpp>
#include <cereal/types/vector.hpp>
#include <cereal/types/tuple.hpp>
#include <fstream>
#include "cerealize_eigen_matrix.hpp"

#include <stdio.h>
#include <stdlib.h>
#include <iostream>

#include "lie_utils.hpp"

#include <string>
#include <sstream>
#include <limits.h>
#include <unistd.h>
#include <math.h> 

std::string getexepath()
{
  char result[ PATH_MAX ];
  ssize_t count = readlink( "/proc/self/exe", result, PATH_MAX );
  return std::string( result, (count > 0) ? count : 0 );
}

double covariance_error(const Eigen::MatrixXd& Sigma_MC, const Eigen::MatrixXd& Sigma_test)
{
  return sqrt( ( (Sigma_test - Sigma_MC).transpose() * (Sigma_test - Sigma_MC) ).trace() );
}

///////////////////////////
// Cereal Serialization
class PoseData
{
 public:
  std::vector< Eigen::MatrixXd > final_poses;
  
  std::list< std::tuple<unsigned int, unsigned int> > indices;
  std::list< Eigen::MatrixXd > relative_poses;

  template<class Archive>
  void serialize(Archive & archive)
  {
    archive( final_poses, indices, relative_poses );
  }
};
  
class CovData
{
 public:
  std::list< std::tuple<unsigned int, unsigned int> > indices;

  std::list< Eigen::MatrixXd > covariance_blocks;

  template<class Archive>
  void serialize(Archive & archive)
  {
    archive( indices, covariance_blocks );
  }
};

////////////////////////////////////////////////////
// Conversion Functions

Lie::SE3 xyzrph_to_SE3(const Eigen::VectorXd& xyzrph)
{
  Lie::SE3 H(xyzrph(0),
             xyzrph(1),
             xyzrph(2),
             xyzrph(3),
             xyzrph(4),
             xyzrph(5));
  return H;
}

Eigen::VectorXd SE3_to_xyzrph(Lie::SE3& H)
{
  double x, y, z, r, p, h;

  auto t = H.t();
  x = t(0); y = t(1); z = t(2);
  auto R = H.R()();
  h = atan2(R(1,0), R(0,0));
  double sh = sin(h);
  double ch = cos(h);
  p = atan2(-R(2,0), R(0,0)*ch + R(1,0)*sh);
  r = atan2 (R(0,2)*sh - R(1,2)*ch, -R(0,1)*sh + R(1,1)*ch);

  Eigen::VectorXd xyzrph(6);
  xyzrph << x, y, z, r, p, h;

  return xyzrph;
}

Lie::SE3 SE2_mat_to_SE3(const Eigen::MatrixXd& H)
{
  double x, y, z, r, p, h;
  z = 0;
  r = 0;
  p = 0;

  x = H(0,2);
  y = H(1,2);
  h = atan2(H(1,0), H(0,0));

  //  Eigen::VectorXd xyzrph(6);
  //  xyzrph << x, y, z, r, p, h;

  return Lie::SE3(x, y, z, r, p, h);
}

Lie::SE3 SE2_vec_to_SE3(const Eigen::VectorXd& xyt)
{
  double x, y, z, r, p, h;
  z = 0;
  r = 0;
  p = 0;

  x = xyt(0);
  y = xyt(1);
  h = xyt(2);

  //  Eigen::VectorXd xyzrph(6);
  //  xyzrph << x, y, z, r, p, h;

  return Lie::SE3(x, y, z, r, p, h);
}





///////////////////////////////////////////////////////
// Evaluation Function

// double evaluate_SSC_innovation_2d(const Eigen::MatrixXd& H_12_true,
//                                   const Eigen::MatrixXd& H_g1_est,
//                                   const Eigen::MatrixXd& H_g2_est,
//                                   const Eigen::MatrixXd& Sigma_block_est,
//                                   Eigen::MatrixXd& sol)
// {
//   Eigen::VectorXd x_12_true(3);
//   x_12_true << H_12_true(0,2), H_12_true(1,2), atan2(H_12_true(1,0), H_12_true(0,0));

//   Eigen::VectorXd x_g1_est(3);
//   x_g1_est << H_g1_est(0,2), H_g1_est(1,2), atan2(H_g1_est(1,0), H_g1_est(0,0));
//   Eigen::VectorXd x_g2_est(3);
//   x_g2_est << H_g2_est(0,2), H_g2_est(1,2), atan2(H_g2_est(1,0), H_g2_est(0,0));  

//   Eigen::MatrixXd J = MR::SSC::tail2tail_SE2_jac(x_g1_est, x_g2_est);
//   auto x_12_est = MR::SSC::tail2tail_SE2(x_g1_est, x_g2_est);
//   auto Sigma_12 = J * Sigma_block_est * J.transpose();

//   sol = Sigma_12;
  
//   auto error = x_12_true - x_12_est;
//   auto innovation = error.transpose() * Sigma_12.inverse() * error;

//   return innovation(0);
// }

Eigen::MatrixXd expand_2D_covariance(const Eigen::MatrixXd& cov_6x6)
{
  Eigen::MatrixXd cov_12x12 = Eigen::MatrixXd::Zero(12,12);
  int a, b, c, d;
  a = b = 0; c = d = 0;
  cov_12x12.block(0+a,0+b,2,2) = cov_6x6.block(0+c,0+d,2,2);
  cov_12x12.block(0+a,5+b,2,1) = cov_6x6.block(0+c,2+d,2,1);
  cov_12x12.block(5+a,0+b,1,2) = cov_6x6.block(2+c,0+d,1,2);
  cov_12x12(5+a,5+b) = cov_6x6(2+c,2+d);

  a = 6; b = 0; c = 3; d = 0;
  cov_12x12.block(0+a,0+b,2,2) = cov_6x6.block(0+c,0+d,2,2);
  cov_12x12.block(0+a,5+b,2,1) = cov_6x6.block(0+c,2+d,2,1);
  cov_12x12.block(5+a,0+b,1,2) = cov_6x6.block(2+c,0+d,1,2);
  cov_12x12(5+a,5+b) = cov_6x6(2+c,2+d);

  a = 0; b = 6; c = 0; d = 3;  
  cov_12x12.block(0+a,0+b,2,2) = cov_6x6.block(0+c,0+d,2,2);
  cov_12x12.block(0+a,5+b,2,1) = cov_6x6.block(0+c,2+d,2,1);
  cov_12x12.block(5+a,0+b,1,2) = cov_6x6.block(2+c,0+d,1,2);
  cov_12x12(5+a,5+b) = cov_6x6(2+c,2+d);

  a = b = 6; c = d = 3;
  cov_12x12.block(0+a,0+b,2,2) = cov_6x6.block(0+c,0+d,2,2);
  cov_12x12.block(0+a,5+b,2,1) = cov_6x6.block(0+c,2+d,2,1);
  cov_12x12.block(5+a,0+b,1,2) = cov_6x6.block(2+c,0+d,1,2);
  cov_12x12(5+a,5+b) = cov_6x6(2+c,2+d);

  return cov_12x12;
}

//Lie::UncertainGroupElementRef<Lie::SE3, Lie::UncertainState<Lie::SE3> > 
// evaluate_proposed_innovation_2d(
//     const Eigen::MatrixXd& H_12_true,
//     const Eigen::MatrixXd& H_g1_est,
//     const Eigen::MatrixXd& H_g2_est,
//     const Eigen::MatrixXd& Sigma_block_est,
//     double& innovation)
// {

//   auto T_g1_mu = SE2_mat_to_SE3(H_g1_est);
//   auto T_g2_mu = SE2_mat_to_SE3(H_g2_est);

  
//   //  std::cout << "\n\n" << Sigma_block_est << "\n";
  
//   Eigen::MatrixXd Sigma_g1g2 = expand_2D_covariance(Sigma_block_est);
//   //  std::cout << Sigma_g1g2 << "\n";

//   auto joint_state = Lie::make_uncertain_state(
//       std::make_tuple(T_g1_mu, T_g2_mu), Sigma_g1g2);


//   auto T_g1 = std::get<0>(joint_state);
//   auto T_g2 = std::get<1>(joint_state);  

//   auto T_12 = Lie::between(T_g1, T_g2);
  
//   auto T_12_true = SE2_mat_to_SE3(H_12_true);

//   auto error = Lie::compose(T_12.mu(), T_12_true.inverse());
//   auto error_vec = Lie::SE3::Log(error);

//   //  std::cout << error_vec.transpose();
  
//   Eigen::VectorXd error_vec_2d(3);
//   error_vec_2d << error_vec(0), error_vec(1), error_vec(5);

//   Eigen::MatrixXd cov = T_12.marginal_cov();
//   Eigen::MatrixXd cov_2d(3,3);
//   cov_2d.topLeftCorner(2,2) = cov.topLeftCorner(2,2);
//   cov_2d.topRightCorner(1,1) = cov.topRightCorner(1,1);
//   cov_2d.bottomRightCorner(1,1) = cov.bottomRightCorner(1,1);
//   cov_2d.bottomLeftCorner(1,1) = cov.bottomLeftCorner(1,1);

  
//   innovation = error_vec_2d.transpose() * cov_2d.inverse() * error_vec_2d;

//   //  exit(0);
//   return T_12;//innovation(0);
// }

//Lie::UncertainGroupElementRef<Lie::SE3, Lie::UncertainState<Lie::SE3> > 
Eigen::MatrixXd
calculate_mc_relative_pose_cov(
    const Eigen::MatrixXd& H_g1_est,
    const Eigen::MatrixXd& H_g2_est,
    const Eigen::MatrixXd& Sigma_g1g2_est)
{
  int NUM_SAMPLES = 1000;
  Eigen::MatrixXd Sigma_g1g2 = expand_2D_covariance(Sigma_g1g2_est);
  Eigen::VectorXd zero = Eigen::VectorXd::Zero(12);
  Eigen::MatrixXd xi = MR::STAT::sample_mvg(zero, Sigma_g1g2, NUM_SAMPLES);

  auto T_g1_mu = SE2_mat_to_SE3(H_g1_est);
  auto T_g2_mu = SE2_mat_to_SE3(H_g2_est);  

  auto T_12_mu = Lie::between(T_g1_mu, T_g2_mu);


  Eigen::MatrixXd xi_samples(6, NUM_SAMPLES);
  
  for(int i=0;i<NUM_SAMPLES;i++)
  {
    auto T_g1_sample = Lie::compose( Lie::SE3::Exp(xi.col(i).head<6>()),
                                     T_g1_mu );
    auto T_g2_sample = Lie::compose( Lie::SE3::Exp(xi.col(i).tail<6>()),
                                     T_g2_mu );

    auto T_12_sample = Lie::between( T_g1_sample, T_g2_sample );

    Eigen::VectorXd xi_sample = Lie::SE3::Log(Lie::compose(T_12_sample, T_12_mu.inverse()));
    xi_samples.col(i) = xi_sample;
  }

  Eigen::MatrixXd Sigma_12_MC = MR::STAT::mvg_cov(xi_samples);
  return Sigma_12_MC;
}

Eigen::MatrixXd 
calculate_relative_pose_cov_independent(
    const Eigen::MatrixXd& H_g1_est,
    const Eigen::MatrixXd& H_g2_est,
    const Eigen::MatrixXd& Sigma_g1g2_est)
{

  auto T_g1_mu = SE2_mat_to_SE3(H_g1_est);
  auto T_g2_mu = SE2_mat_to_SE3(H_g2_est);

  Eigen::MatrixXd Sigma_g1g2 = expand_2D_covariance(Sigma_g1g2_est);

  auto T_g1 = Lie::make_uncertain_state(T_g1_mu, Sigma_g1g2.topLeftCorner(6,6));
  auto T_g2 = Lie::make_uncertain_state(T_g2_mu, Sigma_g1g2.bottomLeftCorner(6,6));

  auto T_12 = Lie::between(T_g1, T_g2);

  return T_12.marginal_cov();
}

Eigen::MatrixXd 
calculate_relative_pose_cov_joint(
    const Eigen::MatrixXd& H_g1_est,
    const Eigen::MatrixXd& H_g2_est,
    const Eigen::MatrixXd& Sigma_g1g2_est)
{
  auto T_g1_mu = SE2_mat_to_SE3(H_g1_est);
  auto T_g2_mu = SE2_mat_to_SE3(H_g2_est);
  
  Eigen::MatrixXd Sigma_g1g2 = expand_2D_covariance(Sigma_g1g2_est);

  auto joint_state = Lie::make_uncertain_state(
      std::make_tuple(T_g1_mu, T_g2_mu), Sigma_g1g2);

  auto T_g1 = std::get<0>(joint_state);
  auto T_g2 = std::get<1>(joint_state);  

  auto T_12 = Lie::between(T_g1, T_g2);

  return T_12.marginal_cov();
}



// evaluate_independent_innovation_2d(
//     const Eigen::MatrixXd& H_12_true,
//     const Eigen::MatrixXd& H_g1_est,
//     const Eigen::MatrixXd& H_g2_est,
//     const Eigen::MatrixXd& Sigma_block_est,
//     double& innovation)
// {

//   auto T_g1_mu = SE2_mat_to_SE3(H_g1_est);
//   auto T_g2_mu = SE2_mat_to_SE3(H_g2_est);

  
//   //  std::cout << "\n\n" << Sigma_block_est << "\n";
  
//   Eigen::MatrixXd Sigma_g1g2 = expand_2D_covariance(Sigma_block_est);
//   //  std::cout << Sigma_g1g2 << "\n";

//   auto joint_state = Lie::make_uncertain_state(
//       std::make_tuple(T_g1_mu, T_g2_mu), Sigma_g1g2);


//   auto T_g1 = Lie::make_uncertain_state(T_g1_mu, Sigma_g1g2.topLeftCorner(6,6));
//   auto T_g2 = Lie::make_uncertain_state(T_g2_mu, Sigma_g1g2.bottomLeftCorner(6,6));

//   auto T_12 = Lie::between(T_g1, T_g2);
  
//   auto T_12_true = SE2_mat_to_SE3(H_12_true);

//   auto error = Lie::compose(T_12.mu(), T_12_true.inverse());
//   auto error_vec = Lie::SE3::Log(error);

//   //  std::cout << error_vec.transpose();
  
//   Eigen::VectorXd error_vec_2d(3);
//   error_vec_2d << error_vec(0), error_vec(1), error_vec(5);

//   Eigen::MatrixXd cov = T_12.marginal_cov();
//   Eigen::MatrixXd cov_2d(3,3);
//   cov_2d.topLeftCorner(2,2) = cov.topLeftCorner(2,2);
//   cov_2d.topRightCorner(1,1) = cov.topRightCorner(1,1);
//   cov_2d.bottomRightCorner(1,1) = cov.bottomRightCorner(1,1);
//   cov_2d.bottomLeftCorner(1,1) = cov.bottomLeftCorner(1,1);

  
//   innovation = error_vec_2d.transpose() * cov_2d.inverse() * error_vec_2d;

//   //  exit(0);
//   return T_12;//innovation(0);
// }

// double histogram(std::vector<double> data,
//                  std::vector<double> bins,
//                  std::string title,
//                  bool plot)
// {
//   std::vector<int> counts;
//   std::vector<double> mid;
//   for(int i=0;i<bins.size()-1;i++)
//   {
//     counts.push_back(0);
//     mid.push_back((bins[i+1] - bins[i])/2.0 + bins[i]);
//   }

//   int num_over_max = 0;
//   for( auto d : data )
//   {
//     int i=0;
//     for(;i<bins.size()-1;i++)
//     {
//       if( d < bins[i+1])
//       {
//         counts[i]++;
//         break;
//       }
//     }
//     if(i == bins.size()-1)
//     {
//       num_over_max++;
//     }
//   }

//   std::cout << num_over_max << " were over max bin.\n";

//   if(plot)
//   {
//     plt::figure();
//     plt::stem(mid, counts);
//     plt::title(title);
//   }
  
//   std::cout << "Num points: " << data.size() <<
//       "\n" << counts[0] <<
//       ", " << counts[1] <<
//       ", " << counts[2] <<
//       ", " << counts[3] <<
//       "\n";
//   std::cout
//            << mid[0] <<
//       ", " << mid[1] <<
//       ", " << mid[2] <<
//       ", " << mid[3] <<
//       "\n";
//   return num_over_max;
// }


///////////////////////////////////////////////////////
// Plot Trajectories
void plot_2d_trajectory(const PoseData& p_data)
{
  std::vector<double> x;
  std::vector<double> y;

  int i = 0;
  
  for(auto& p : p_data.final_poses)
  {
    //    std::cout << i << "\n" << p << "\n";
    x.push_back(p(0,2));
    y.push_back(p(1,2));
    i++;
  }
  
  //  plt::figure();
  //  plt::figure_size(600,300);
  plt::plot(x,y);
  
}

///////////////////////////////////////////////////////
// Plot Correlation

double pearsons_correlation(double var_a,
                            double var_b,
                            double cov_ab)
{
  return cov_ab/(sqrt(var_a)*sqrt(var_b));
}

std::tuple<double, double, double>
HSL_to_RGB(double h, double s, double l)
{
  double c = (1 - abs(2*l -1))*s;
  double h_p = h/60;
  double x = c * (1 - abs( fmod(h_p, 2.0) - 1));
  double r1, g1, b1;
  if(h > 360 || h < 0)
  {
    r1 = g1 = b1 = 0;
  }
  else if(h_p >= 0 && h_p <= 1)
  {
    r1 = c; g1 = x; b1 = 0;
  }
  else if(h_p >= 1 && h_p <= 2)
  {
    r1 = x; g1 = c; b1 = 0;
  }
  else if(h_p >= 2 && h_p <= 3)
  {
    r1 = 0; g1 = c; b1 = x;
  }
  else if(h_p >= 3 && h_p <= 4)
  {
    r1 = 0; g1 = x; b1 = c;
  }
  else if(h_p >= 4 && h_p <= 5)
  {
    r1 = x; g1 = 0; b1 = c;
  }
  else 
  {
    r1 = c; g1 = 0; b1 = x;
  }

  double m = l - c/2;
  return std::make_tuple(r1 + m,
                         g1 + m,
                         b1 + m);
}

std::tuple<double, double, double>
HSV_to_RGB(double h, double s, double v)
{
  double c = v*s;
  double h_p = h/60;
  double x = c * (1 - abs( fmod(h_p, 2.0) - 1));
  double r1, g1, b1;
  if(h > 360 || h < 0)
  {
    r1 = g1 = b1 = 0;
  }
  else if(h_p >= 0 && h_p <= 1)
  {
    r1 = c; g1 = x; b1 = 0;
  }
  else if(h_p >= 1 && h_p <= 2)
  {
    r1 = x; g1 = c; b1 = 0;
  }
  else if(h_p >= 2 && h_p <= 3)
  {
    r1 = 0; g1 = c; b1 = x;
  }
  else if(h_p >= 3 && h_p <= 4)
  {
    r1 = 0; g1 = x; b1 = c;
  }
  else if(h_p >= 4 && h_p <= 5)
  {
    r1 = x; g1 = 0; b1 = c;
  }
  else 
  {
    r1 = c; g1 = 0; b1 = x;
  }

  double m = v-c;
  return std::make_tuple(r1 + m,
                         g1 + m,
                         b1 + m);
}


std::tuple<double, double, double>
corr_to_color(double corr)
{
  assert(corr >= 0 );
  assert(corr <= 1 );  

  auto rgb = HSV_to_RGB(270, 0, 1-corr);
  return rgb;
}

std::tuple<double, double, double>
error_to_color(double error, double max_error)
{
  double val = error/max_error;

  if(val > 1) val = 1;
      
  assert(val >= 0 );
  assert(val <= 1 );  

  //  auto rgb = HSL_to_RGB(270, 0.75, 1-val);
  //  auto rgb = HSV_to_RGB(270, val, 1);
  //  auto rgb = HSV_to_RGB(30, val, 1);
  //  auto rgb = HSV_to_RGB(0, val, 1);
  auto rgb = HSL_to_RGB(0, 1, 1-val*0.75);        
  return rgb;
}

template <typename T>
std::vector<size_t> sort_indexes(const std::vector<T> &v, bool flip_order=false) {

  std::vector<size_t> idx(v.size());
  iota(idx.begin(), idx.end(), 0);

  // sort indexes based on comparing values in v
  if(!flip_order)
  {
    sort(idx.begin(), idx.end(),
         [&v](size_t i1, size_t i2) {return v[i1] < v[i2];});
  }
  else
  {
    sort(idx.begin(), idx.end(),
         [&v](size_t i1, size_t i2) {return v[i1] > v[i2];});
  }



  return idx;
}

void plot_2d_correlation(
    const PoseData& p_data,
    std::vector< std::tuple<unsigned int, unsigned int, Eigen::MatrixXd> > pose_data,
    int offset=0)
{
  // Plot trajectory on bottom
  //  plt::figure();
  //plot_2d_trajectory(p_data);
  plt::figure_size(600,300);

  std::vector<double> correlation;

  for(auto t : pose_data)
  {
    //    auto id1 = std::get<0>(t);
    //    auto id2 = std::get<1>(t);
    auto joint_cov = std::get<2>(t);

    //    std::vector<double> x = {p_data.final_poses[id1](0,2), p_data.final_poses[id2](0,2)};
    //    std::vector<double> y = {p_data.final_poses[id1](1,2), p_data.final_poses[id2](1,2)};

    //    int offset = 2;
    double var_a = joint_cov(offset, offset);
    double var_b = joint_cov(offset+3, offset+3);
    double cov_ab = joint_cov(offset, offset+3);

    double corr = pearsons_correlation(var_a, var_b, cov_ab);
    correlation.push_back(corr);
    
    //    corr = 0;
    //    plt::plot(x, y, {{"color", std::to_string(1 - abs(corr))}});
    //plt::plot_color(x, y, corr_to_color(abs(corr)));
  }

  for(auto i : sort_indexes(correlation))
  {
    auto pair = pose_data[i];
    auto id1 = std::get<0>(pair);
    auto id2 = std::get<1>(pair);

    std::vector<double> x = {p_data.final_poses[id1](0,2), p_data.final_poses[id2](0,2)};
    std::vector<double> y = {p_data.final_poses[id1](1,2), p_data.final_poses[id2](1,2)};

    auto corr = correlation[i];

    plt::plot_color(x, y, corr_to_color(abs(corr)));
    //plt::plot(x, y, {{"color", std::to_string(1 - abs(corr))}});    
  }


  // std::string title = "Correlation";
  // switch(offset)
  // {
  //   case 0:
  //     title = "X - " + title;
  //     break;
  //   case 1:
  //     title = "Y - " + title;
  //     break;    
  //   case 2:
  //     title = "Theta - " + title;
  //     break;
  // }
        
  plot_2d_trajectory(p_data);
  
  //  plt::title(title);
}


void plot_covariance_error(
    const PoseData& p_data,
    std::vector< std::tuple<unsigned int, unsigned int, Eigen::MatrixXd> > pose_data,
    std::vector<double> cov_error,
    double max_error)
{
  plt::figure_size(600,300);  


  for(auto i : sort_indexes(cov_error))
  {
    auto pair = pose_data[i];
    auto id1 = std::get<0>(pair);
    auto id2 = std::get<1>(pair);

    std::vector<double> x = {p_data.final_poses[id1](0,2), p_data.final_poses[id2](0,2)};
    std::vector<double> y = {p_data.final_poses[id1](1,2), p_data.final_poses[id2](1,2)};

    plt::plot_color(x, y, error_to_color(abs(cov_error[i]), max_error));
  }

  plot_2d_trajectory(p_data);
}


std::vector< std::vector<double> >
evaluate_correctness(const std::string& gt_pose_datafile,
                     const std::string& dataset_pose_datafile,                          
                     const std::string& dataset_lie_cov_datafile,
                     const std::string& dataset_ssc_cov_datafile,
                     int pose_offset,
                     bool plot,
                     double max_error)    
{

  std::cout << "Pose Offset: " << pose_offset << " =========================================================\n";
  if(plot)
    
    std::cout << "Plot is True\n";
  
  //////////////////////////////////////////////////////////////////////////
  // LOAD DATA
  //////////////////////////////////////////////////////////////////////////
  
  /////////////////////////////////////////
  // Load groundtruth pose data
  std::cout << "Reading gt pose data...";
  std::string path = getexepath();
  path.erase(path.end()-23, path.end());
  std::string filename = path + gt_pose_datafile;
  std::cout << filename << "\n";
  std::ifstream in(filename.c_str(), std::ios::in | std::ios::binary);
  //  std::require(in, "Cannot open relative_pose file.");

  PoseData gt_pose_data;
  {
    cereal::BinaryInputArchive iarchive(in);
    iarchive(gt_pose_data);
  }

  in.close();
  std::cout << "Finished.\n";

  //  std::cout << gt_pose_data.final_poses[0] << "\n";

  /////////////////////////////////////////
  // Load dataset pose data
  std::cout << "Reading dataset pose data...";
  filename = path + dataset_pose_datafile;
  std::cout << filename << "\n";
  std::ifstream in1(filename.c_str(), std::ios::in | std::ios::binary);
  //  std::require(in, "Cannot open relative_pose file.");

  PoseData pose_data;
  {
    cereal::BinaryInputArchive iarchive(in1);
    iarchive(pose_data);
  }

  in1.close();
  std::cout << "Finished.\n";

  /////////////////////////////////////////
  // Load covariance data (Lie Algebra)
  std::cout << "Reading lie covariance data...";
  filename = path + dataset_lie_cov_datafile;
  std::cout << filename << "\n";
  std::ifstream in2(filename.c_str(), std::ios::in | std::ios::binary);                   

  //  std::require(in2, "Cannot open relative_pose file.");

  CovData cov_data_lie;
  {
    cereal::BinaryInputArchive iarchive(in2);
    iarchive(cov_data_lie);
  }

  in2.close();
  std::cout << "Finished.\n";

  /////////////////////////////////////////
  // Load covariance data (SSC)
  std::cout << "Reading SSC covariance data...";
  filename = path + dataset_ssc_cov_datafile;
  std::cout << filename << "\n";
  std::ifstream in3(filename.c_str(), std::ios::in | std::ios::binary);                   

  //  std::require(in2, "Cannot open relative_pose file.");

  CovData cov_data_ssc;
  {
    cereal::BinaryInputArchive iarchive(in3);
    iarchive(cov_data_ssc);
  }

  in3.close();
  std::cout << "Finished.\n";

  
  // std::cout << std::get<0>(pose_data.indices.front()) << ", " << std::get<1>(pose_data.indices.front()) << "\n";  
  // std::cout << std::get<0>(cov_data.indices.front()) << ", " << std::get<1>(cov_data.indices.front()) << "\n";
  // std::cout << pose_data.relative_poses.front() << "\n";
  // std::cout << cov_data.covariance_blocks.front() << "\n";

  //Evaluate relative pose
  // std::vector<double> ssc_innov;
  // std::vector<double> prop_innov;
  // std::vector<double> indep_innov;  
  // double ssc_unlikely = 0;
  // double prop_unlikely = 0;
  // int i = 0;

  std::vector< std::tuple<unsigned int, unsigned int, Eigen::MatrixXd> > used_pairs;

  // std::vector< std::tuple<unsigned int, unsigned int, Eigen::MatrixXd> > ssc_sol;
  // std::vector<
  //   std::tuple<
  //     unsigned int,
  //     unsigned int,
  //     Lie::UncertainGroupElementRef<Lie::SE3, Lie::UncertainState<Lie::SE3> > > > indep_sol;
  // std::vector<
  //   std::tuple<
  //     unsigned int,
  //     unsigned int,
  //     Lie::UncertainGroupElementRef<Lie::SE3, Lie::UncertainState<Lie::SE3> > > > prop_sol;

  std::vector<double> joint_cov_error;
  std::vector<double> indep_cov_error;
  int i=0;

  while(! pose_data.indices.empty())
  {

    
    auto id1 = std::get<0>(pose_data.indices.front());
    auto id2 = std::get<1>(pose_data.indices.front());

    if(abs(id2 - id1) != pose_offset)
    {
      pose_data.indices.pop_front();
      gt_pose_data.relative_poses.pop_front();
      cov_data_lie.covariance_blocks.pop_front();
      cov_data_ssc.covariance_blocks.pop_front();
      continue;
    }



    //    if(!plot)
    //    {
    if(i % 100 == 0)
    {
      std::cout << i << ", " << std::flush;
    }

      
      // Calculate MC Cov for Pair
      Eigen::MatrixXd MC_cov = calculate_mc_relative_pose_cov(pose_data.final_poses[id1],
                                                              pose_data.final_poses[id2],
                                                              cov_data_lie.covariance_blocks.front());

      // Calculate Joint Cov for Pair
      Eigen::MatrixXd Joint_cov = calculate_relative_pose_cov_joint(pose_data.final_poses[id1],
                                                                    pose_data.final_poses[id2],
                                                                    cov_data_lie.covariance_blocks.front());

      // Calculate Joint Cov for Pair
      Eigen::MatrixXd Indep_cov = calculate_relative_pose_cov_independent(pose_data.final_poses[id1],
                                                                          pose_data.final_poses[id2],
                                                                          cov_data_lie.covariance_blocks.front());

      // Evaluate Error
      double pair_joint_cov_error = covariance_error(MC_cov, Joint_cov);
      double pair_indep_cov_error = covariance_error(MC_cov, Indep_cov);    

      joint_cov_error.push_back(pair_joint_cov_error);
      indep_cov_error.push_back(pair_indep_cov_error);
      //    }
    
    used_pairs.push_back(
        std::make_tuple(id1, id2, cov_data_lie.covariance_blocks.front()));

    pose_data.indices.pop_front();
    gt_pose_data.relative_poses.pop_front();
    cov_data_lie.covariance_blocks.pop_front();
    cov_data_ssc.covariance_blocks.pop_front();
    i++;
  }
  std::cout << i << "\n";

  // std::vector<double> bins;
  // double b=0;
  // while(b < 13.9)
  // {
  //   bins.push_back(b);
  //   b += 0.1;
  // }
  
  // double ssc_missed = histogram(ssc_innov, bins, "SSC Mahalanobis Distance Histogram (13.9 ~ 99.7%)", false);

  // double indep_missed = histogram(indep_innov, bins, "Indep Lie Mahalanobis Distance Histogram (13.9 ~ 99.7%)", false);
  
  // double prop_missed = histogram(prop_innov, bins, "Joint Lie Mahalanobis Distance Histogram (13.9 ~ 99.7%)", false);

  //  plot_2d_trajectories(pose_data);
  if(plot)
  {
    plot_2d_correlation(pose_data, used_pairs, 0);
    plot_2d_correlation(pose_data, used_pairs, 1);
    plot_2d_correlation(pose_data, used_pairs, 2);

    plot_covariance_error(pose_data, used_pairs, joint_cov_error, max_error);
    plot_covariance_error(pose_data, used_pairs, indep_cov_error, max_error);    
  }


  std::vector< std::vector<double> > result;
  result.push_back(joint_cov_error);
  result.push_back(indep_cov_error);
  return result;
}

double std_dev(const std::vector<double> data)
{
  double mean = std::accumulate( data.begin(), data.end(), 0.0)/data.size();
  
  double var = 0;
  for( int n = 0; n < data.size(); n++ )
  {
    var += (data[n] - mean) * (data[n] - mean);
  }
  var /= data.size();
  return sqrt(var);
}
    
    

int main()
{


  
  std::vector<double> eval_pose_offsets = {5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 100, 200, 500};
  //std::vector<double> eval_pose_offsets = {};

  std::vector<double> joint_error;
  std::vector<double> indep_error;  
  
  // std::vector<double> indep_mean;
  // std::vector< double > indep_err_bar;
  // //std::vector< std::vector<double> > indep_err_bar;  
  // // std::vector<double> empty = {};
  // // indep_err_bar.push_back( empty );
  // // indep_err_bar.push_back( empty );  


  // std::vector<double> joint_mean;
  // std::vector< double > joint_err_bar;  
  // //  std::vector< std::vector<double> > joint_err_bar;
  // // joint_err_bar.push_back( empty );
  // // joint_err_bar.push_back( empty );  

  //  double MAX_ERROR = 10;

  for(int i=0;i<eval_pose_offsets.size();i++)
  {
    auto result = 
        evaluate_correctness("../../test_data/manhattanOlson3500_groundtruth.txt_pose_data.cereal",
                             "../../test_data/manhattanOlson3500.txt_pose_data.cereal",
                             "../../test_data/manhattanOlson3500.txt_covariances.cereal_lie",
                             "../../test_data/manhattanOlson3500.txt_covariances.cereal",
                             eval_pose_offsets[i],
                             false,
                             0);

    for(auto error : result[0])
      joint_error.push_back(error);
    for(auto error : result[1])
      indep_error.push_back(error);    

    // indep_mean.push_back( std::accumulate( result[1].begin(), result[1].end(), 0.0)/result[1].size() );
    // double indep_max = *std::max_element(result[1].begin(), result[1].end());
    // // double indep_min = *std::min_element(result[1].begin(), result[1].end());
    // // indep_err_bar[1].push_back(indep_max - indep_mean[i]);
    // // indep_err_bar[0].push_back(indep_mean[i] - indep_min);    
    // indep_err_bar.push_back(std_dev( result[1] ));
    

    // joint_mean.push_back( std::accumulate( result[0].begin(), result[0].end(), 0.0)/result[0].size() );
    // // double joint_max = *std::max_element(result[0].begin(), result[0].end());
    // // double joint_min = *std::min_element(result[0].begin(), result[0].end());
    // // joint_err_bar[1].push_back(joint_max - joint_mean[i]);
    // // joint_err_bar[0].push_back(joint_mean[i] - joint_min);
    // joint_err_bar.push_back(std_dev( result[0] ));    
    
    // //    plt::boxplot(result, {{"notch", "True"}, {"patch_artist", "True"}});
    // // plt::boxplot(result[0], {{"positions", "(1)"}});
    // // plt::boxplot(result[1], {{"positions", "(2)"}});
    // // plt::boxplot(result[2], {{"positions", "(3)"}});    
    // //    plt::named_boxplot("Joint Relative Pose (Proposed)", result[0]);
    // std::cout << "MAX: " << indep_max << "\n";
  }

  //  plt::errorbar(eval_pose_offsets, indep_mean, indep_err_bar);
  //  plt::errorbar(eval_pose_offsets, joint_mean, joint_err_bar);  

  //  plt::xlim(0, 60);
  
  //  plt::plot(std::vector<double>({0.0, 3.5}), std::vector<double>({16.266, 16.266}), "b");
  
  //  std::vector<double> pose_offsets = {2, 5, 10, 25, 50, 100};
  //  std::vector<bool> offsets_to_plot = {false, true, false, true, true, false};

  double mean_joint_error = std::accumulate( joint_error.begin(), joint_error.end(), 0.0)/joint_error.size();
  double stddev_joint_error = std_dev(joint_error);

  double mean_indep_error = std::accumulate( indep_error.begin(), indep_error.end(), 0.0)/indep_error.size();
  double stddev_indep_error = std_dev(indep_error);  




  // Max error for color scaling set at 2 std deviations above the mean
  double MAX_ERROR = 2.0*stddev_indep_error + mean_indep_error;
  if(MAX_ERROR == 0 || isnan(MAX_ERROR)) MAX_ERROR = 7.5;


  
  
  // Plot Correlation
  std::vector<double> pose_offsets = {50, 500};
  //  std::vector<double> pose_offsets = {50};  
  
  for(int i=0;i<pose_offsets.size();i++)
  {
    auto result = 
        evaluate_correctness("../../test_data/manhattanOlson3500_groundtruth.txt_pose_data.cereal",
                             "../../test_data/manhattanOlson3500.txt_pose_data.cereal",
                             "../../test_data/manhattanOlson3500.txt_covariances.cereal_lie",
                             "../../test_data/manhattanOlson3500.txt_covariances.cereal",
                             pose_offsets[i],
                             true,
                             MAX_ERROR);
  }

  std::cout << "Joint Error Mean: " << mean_joint_error << "\n";
  std::cout << "Joint Error StdDev: " << stddev_joint_error << "\n";

  std::cout << "Indep Error Mean: " << mean_indep_error << "\n";
  std::cout << "Indep Error StdDev: " << stddev_indep_error << "\n";
  std::cout << "Num Pose Pairs: " << joint_error.size() << "\n";    

  

  plt::show();
}
