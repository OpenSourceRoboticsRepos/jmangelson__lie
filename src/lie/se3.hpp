#ifndef __LIE_SE3_HPP
#define __LIE_SE3_HPP

#include <Eigen/Core>
#include <iostream>

#include "so3.hpp"

namespace Lie
{

typedef Eigen::Matrix<double, 4, 4, Eigen::RowMajor> Matrix4dRow;
typedef Eigen::Matrix<double, 6, 6, Eigen::RowMajor> Matrix6dRow;
typedef Eigen::Matrix<double, 6, 1>  Vector6d;

////////////////////////////////////////////////
// The SE3 class represents an element of SE(3) 
////////////////////////////////////////////////
class SE3
{
 private:
  Matrix4dRow H_;

 public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  SE3()
      : H_()
  {
    H_ = Matrix4dRow::Identity();
  }
  
  SE3(const SE3& H)
      : H_(H())
  {}
  
  SE3(const Matrix4dRow& H)
      : H_(H)
  {}

  SE3(const SO3& R,
      const Eigen::Vector3d& t)
      : H_()
  {
    H_.block(0, 0, 3, 3) = R();
    H_.block(0, 3, 3, 1) = t;

    H_(3, 0) = 0;
    H_(3, 1) = 0;
    H_(3, 2) = 0;
    H_(3, 3) = 1;
  }
  
  SE3(double x,
      double y,
      double z,
      double r,
      double p,
      double h)
      : H_()
  {
    
    SO3 R(r, p, h);
    H_.block(0, 0, 3, 3) = R();
    H_(0, 3) = x;
    H_(1, 3) = y;
    H_(2, 3) = z;

    H_(3, 0) = 0;
    H_(3, 1) = 0;
    H_(3, 2) = 0;
    H_(3, 3) = 1;
  }
  
  ~SE3() {}

  SO3 R() const
  {
    SO3 R(H_.block(0, 0, 3, 3));
    return R;
  }

  Eigen::Vector3d t() const
  {
    Eigen::Vector3d t = H_.block(0, 3, 3, 1);
    return t;
  }
  
  SE3 inverse() const
  {
    SE3 inv(this->R().inverse(),
            this->R().inverse()() * this->t() * (-1));
    return inv;
  }
  
  Matrix4dRow operator()() const
  {
    return H_;
  }
};

////////////////////////////////////////////////////////////////////////////
// The se3 class represents an element of se(3) or the lie algebra of SE(3)
////////////////////////////////////////////////////////////////////////////

class se3
{
 private:
  Vector6d xi_;

 public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

  se3()
      : xi_()
  {
    xi_ = Vector6d::Zero();
  }

  se3(const se3& xi_mat)
      : xi_(xi_mat.vec())
  {}

  se3(const Vector6d& xi)
    : xi_(xi)      
  {}

  se3(const Eigen::Vector3d& p,
      const Eigen::Vector3d& w)
    : xi_()      
  {
    xi_.head<3>() = p;
    xi_.tail<3>() = w;
  }

  Vector6d vec() const
  {
    return this->xi_;
  }

  Eigen::Vector3d p() const
  {
    return this->xi_.head<3>();
  }

  Eigen::Vector3d w() const
  {
    return this->xi_.tail<3>();
  }

  Matrix4dRow operator()() const
  {
    Matrix4dRow xi_mat;
    xi_mat <<
                   0,  -this->xi_(5),  this->xi_(4), this->xi_(0),
        this->xi_(5),              0, -this->xi_(3), this->xi_(1),
       -this->xi_(4),   this->xi_(3),             0, this->xi_(2),
                   0,              0,             0,            0;
    return xi_mat;
  }
};


/////////////////////////////////
// Important Operators
/////////////////////////////////

SE3 operator*(const SE3& lhs, const SE3& rhs)
{
  Matrix4dRow result = lhs()*rhs();
  SE3 H = SE3(result);
  return H;
}

std::ostream& operator<<(std::ostream& os, const SE3& rhs)  
{
  os << rhs();
  return os;
}

// Eigen::Vector4d operator*(const SE3& lhs, const Eigen::Vector4d& rhs)
// {
//   Matrix4dRow lhs_mat = lhs();
//   Eigen::Vector4d result = lhs_mat*rhs;
//   return result;
// }

// Eigen::Vector4d operator*(const SE3& lhs, const Eigen::VectorXd& rhs)
// {
//   assert(rhs.rows() == 4);

//   Matrix4dRow lhs_mat = lhs();
//   Eigen::Vector4d result = lhs_mat*rhs;
//   return result;
// }



se3 operator +(const se3& lhs, const se3& rhs)
{
  Vector6d result = lhs.vec() + rhs.vec();
  se3 H = se3(result);
  return H;
}

std::ostream& operator<<(std::ostream& os, const se3& rhs)  
{
  os << rhs();
  return os;
} 

/////////////////////////////////////
// Important Lie Group Operations
/////////////////////////////////////

SE3 exp(const se3& xi)
{
  Eigen::Vector3d p = xi.p();
  so3 w(xi.w());

  Matrix4dRow T = Matrix4dRow::Identity();
  T.block(0,0,3,3) = exp(w)();
  T.block(0,3,3,1) = J_l(w)*p;

  return T;
}

se3 log(const SE3& T)
{
  Eigen::Vector3d t = T.t();

  so3 w = log(T.R());

  Vector6d xi;
  xi.head<3>() = J_l_inv(w)*t;
  xi.tail<3>() = w.vec();

  return se3(xi);      
}

}; // namespace Lie
#endif //__LIE_SE3_HPP
