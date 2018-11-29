#ifndef __LIE_UNCERTAIN_SE3_HPP
#define __LIE_UNCERTAIN_SE3_HPP

#include "lie/se3.hpp"

namespace Lie
{

//////////////////////////////////////////////////////
// This class represents an uncertain element of SE(3)
//////////////////////////////////////////////////////
class Uncertain_SE3 : public UncertainGroupElement<se3, SE3>
{
}


}; // namespace Lie
#endif //__LIE_UNCERTAIN_SE3_HPP
