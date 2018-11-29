#ifndef __LIE_LIE_GROUP_BASE_HPP
#define __LIE_LIE_GROUP_BASE_HPP

#undef NDEBUG
#include <memory>
#include <type_traits>
#include <vector>
#include <tuple>

#include <Eigen/Core>

#include "tuple_get_runtime.hpp"

namespace Lie
{

///////////////////////////////////////
// Base Class for Lie Algebra Types
///////////////////////////////////////
class AlgebraType
{
 private:
  int dim_;

 public:
  AlgebraType(int dim) : dim_(dim)
  {
    assert(dim > 0 && "Dimension of algebra must be positive");
  }
  virtual ~AlgebraType() {};

  int dim() {return this->dim_;}
};

///////////////////////////////////////
// Base Class for Lie Group Types
///////////////////////////////////////
class LieGroupBase
{
 private:
  int dim_;
 public:
  LieGroupBase(int dim) : dim_(dim) {}
  virtual ~LieGroupBase() {};
  
  int algebra_dim() { return dim_; }
};

// LieGroup CRTP Base Class Template
//
// Patterned after Lie group class in gtsam
// gtsam 4.0 gtsam / gtsam / base / Lie.h
//
template <class Class, int N>
class LieGroup : public LieGroupBase
{
  static_assert(N > 0,
                "Dimension N must be positive");
  static_assert(N != Eigen::Dynamic,
                "LieGroup not yet specialized for dynamically sized types.");

 public:
  enum { dimension = N };
  typedef Eigen::Matrix<double, N, 1> TangentVector;

 public:
  LieGroup() :
      LieGroupBase(N)
  {}

  //  int algebra_dim() {return N;}

  virtual ~LieGroup() {};

  const Class & derived() const {
    return static_cast<const Class&>(*this);
  }

  Class inverse() const {
    return derived().inverse();
  }

  Class compose(const Class& g) const {
    return derived() * g;
  }

  Class between(const Class& g) const {
    return derived().inverse() * g;
  }  
  
  static Class Exp(const TangentVector& v) {
    return Class::Exp(v);
  }

  static TangentVector Log(const Class& g) {
    return Class::Log(g);
  }

  static Eigen::Matrix<double, N, N> Ad(const Class& g) {
    return Class::Ad(g);
  }
};


////////////////////////////////////////////////////////////////////////////////////
// Class for Tracking the Estimated Mean and Cov of a Group of Uncertain Elements
////////////////////////////////////////////////////////////////////////////////////
template<bool...> struct check;
template<bool... b> struct check<false, b...>: std::false_type {};
template<bool... b> struct check<true, b...>: check<b...> {};
template<> struct check<>: std::true_type {};

template<typename... T>
class UncertainState
{
  static_assert(check<std::is_base_of<LieGroupBase, T>::value...>::value,
                "Template parameters for UncertainState must have LieGroupBase as base.");
  
 private:
  std::tuple<T ...> mean_;
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> cov_;
  std::vector<int> offset_;
  std::vector<int> algebra_dims_;

  int total_dim;

  template<std::size_t I = 0, typename... Tp>
  inline typename std::enable_if<I == sizeof...(Tp), void>::type
  add_group_elements(std::tuple<Tp...>& t)
  { }

  template<std::size_t I = 0, typename... Tp>
  inline typename std::enable_if<I < sizeof...(Tp), void>::type
  add_group_elements(std::tuple<Tp...>& t)
  {
    LieGroupBase g = std::get<I>(t); // Passed in types must be derived from LieGroupBase
    this->offset_.push_back(this->total_dim);
    this->total_dim += g.algebra_dim();
    this->algebra_dims_.push_back(g.algebra_dim());

    add_group_elements<I + 1, Tp...>(t);
  }
  
 public:
  UncertainState(std::tuple<T...> mean,
                 Eigen::MatrixXd& cov) :
                 
      mean_(mean),
      cov_(cov),
      offset_(),
      algebra_dims_(),
      total_dim(0)
  {
    add_group_elements(mean);

    assert(cov.rows() == this->total_dim);
    assert(cov.cols() == this->total_dim);
  }
  
  ~UncertainState(){};

  const LieGroupBase& mu(int index) {return get_runtime<LieGroupBase>(this->mean_, index);}

  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>  
  marginal_cov(int index)
  {
    assert(index < this->offset_.size() && "Invalid indices passed into marginal covariance");
    assert(index >= 0 && "Invalid indices passed into marginal covariance");
    
    int start = this->offset_[index];
    int dim = this->algebra_dims_[index];
    return this->cov_.block(start, start, dim, dim);
  }
  
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>  
  marginal_cov(std::vector<int> indices)
  {
    int total_dim = 0;
    for(int i : indices)
    {
      assert(i < this->offset_.size() && "Invalid indices passed into marginal covariance");
      assert(i >= 0 && "Invalid indices passed into marginal covariance");
      total_dim += this->algebra_dims_[i];
    }

    Eigen::MatrixXd marginal(total_dim, total_dim);

    int i_local_offset = 0;
    for(int i : indices)
    {
      int i_global_offset = this->offset_[i];
      int i_dim = this->algebra_dims_[i];


      int j_local_offset = 0;
      for(int j : indices)
      {
        int j_global_offset = this->offset_[j];
        int j_dim = this->algebra_dims_[j];

        marginal.block(i_local_offset, j_local_offset, i_dim, j_dim) =
            this->cov_.block(i_global_offset, j_global_offset, i_dim, j_dim);

        j_local_offset += j_dim;
      }

      i_local_offset += i_dim;
    }

    return marginal;
  }
  
  int get_num_objects() {return offset_.size();}
};

/////////////////////////////////////////////////////
// Base Class for a Single Uncertain Group Element
/////////////////////////////////////////////////////
template<typename LieGroupT,
         typename StateT>
class UncertainGroupElementRef
{
 public:
  typedef LieGroupT LieGroupType;
  
 private:
  std::shared_ptr<StateT> source_state_;
  int index_in_state_;

 public:
  UncertainGroupElementRef(std::shared_ptr<StateT> state,
                           int index) :
      source_state_(state),
      index_in_state_(index)
  {
    assert(index >= 0 && index < state->get_num_objects());
  }
  ~UncertainGroupElementRef(){};

  const LieGroupT& mu()
  {
    return dynamic_cast<const LieGroupT&>(this->source_state_->mu(
        this->index_in_state_));
  }

  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>
  marginal_cov()
  {
    return this->source_state_->marginal_cov(
        this->index_in_state_);
  }

};


///////////////////////////////////////////////////////////////////////////////////////////////////
// Template Functions For Composing Two Uncertain/Known LieGroup Elements (of the same group type)
///////////////////////////////////////////////////////////////////////////////////////////////////

// Both Lie Group Elements are Known
template<typename Derived>
typename std::enable_if<std::is_base_of<LieGroupBase, Derived>::value, Derived>::type
compose(const Derived& lhs, const Derived& rhs)
{
  return lhs.compose(rhs);
}

template<typename Derived>
typename std::enable_if<std::is_base_of<LieGroupBase, Derived>::value, Derived>::type
between(const Derived& lhs, const Derived& rhs)
{
  return lhs.between(rhs);
}


// Both Lie Group Elements Uncertain
template<typename UncertainElementRefT>
UncertainGroupElementRef<typename UncertainElementRefT::LieGroupType,
                         UncertainState<typename UncertainElementRefT::LieGroupType> >
compose(const UncertainElementRefT& lhs, const UncertainElementRefT& rhs)
{
  typedef UncertainState<typename UncertainElementRefT::LieGroupType> StateT;
  typedef typename UncertainElementRefT::LieGroupType LieGroupT;
  
  
  LieGroupT mu;
  
  int lie_algebra_dim = mu.algebra_dim();
  Eigen::MatrixXd cov = Eigen::MatrixXd::Identity(lie_algebra_dim,
                                                  lie_algebra_dim);
  
  auto state = std::make_shared< StateT > ( std::make_tuple(mu), cov );

  UncertainGroupElementRef< LieGroupT, StateT > result(state, 0);

  return result;
}

// LHS is known, RHS is uncertain
template<typename UncertainElementRefT>
UncertainGroupElementRef<typename UncertainElementRefT::LieGroupType,
                         UncertainState<typename UncertainElementRefT::LieGroupType> >
compose(const typename UncertainElementRefT::LieGroupType& lhs, const UncertainElementRefT& rhs)
{
  typedef UncertainState<typename UncertainElementRefT::LieGroupType> StateT;
  typedef typename UncertainElementRefT::LieGroupType LieGroupT;
  
  
  LieGroupT mu;
  
  int lie_algebra_dim = mu.algebra_dim();
  Eigen::MatrixXd cov = Eigen::MatrixXd::Identity(lie_algebra_dim,
                                                  lie_algebra_dim);
  
  auto state = std::make_shared< StateT > ( std::make_tuple(mu), cov );

  UncertainGroupElementRef< LieGroupT, StateT > result(state, 0);

  return result;
}

// LHS is known, RHS is uncertain
template<typename UncertainElementRefT>
UncertainGroupElementRef<typename UncertainElementRefT::LieGroupType,
                         UncertainState<typename UncertainElementRefT::LieGroupType> >
compose(const UncertainElementRefT& lhs, const typename UncertainElementRefT::LieGroupType& rhs)
{
  typedef UncertainState<typename UncertainElementRefT::LieGroupType> StateT;
  typedef typename UncertainElementRefT::LieGroupType LieGroupT;
  
  
  LieGroupT mu;
  
  int lie_algebra_dim = mu.algebra_dim();
  Eigen::MatrixXd cov = Eigen::MatrixXd::Identity(lie_algebra_dim,
                                                  lie_algebra_dim);
  
  auto state = std::make_shared< StateT > ( std::make_tuple(mu), cov );

  UncertainGroupElementRef< LieGroupT, StateT > result(state, 0);

  return result;
}

  


}; // namespace Lie
#endif //__LIE_LIE_GROUP_BASE_HPP
