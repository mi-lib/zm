/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_except.h
 * \brief exceptions in C++.
 * \author Zhidao
 */

#ifndef __ZM_EXCEPT_H__
#define __ZM_EXCEPT_H__

/* NOTE: never include this header file in user programs. */

#ifdef __cplusplus

namespace zm {

/*! \brief exceptions thrown in C++.
 *
 * zm::size_mismatch is thrown if the sizes of vectors or matrices given to an operation do not match.
 * zm::zero_division is thrown if a vector or a matrix is divided by zero.
 * zm::sampling_error is thrown if a sampler fails to generate samples required by a method.
 * They are derived from std::invalid_argument, std::domain_error and std::runtime_error, respectively,
 * and the member function what() returns a message.
 */
class size_mismatch : public std::invalid_argument {
 public:
  using std::invalid_argument::invalid_argument;
};

class zero_division : public std::domain_error {
 public:
  using std::domain_error::domain_error;
};

class sampling_error : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};

} /* namespace zm */

#endif /* __cplusplus */

#endif /* __ZM_EXCEPT_H__ */
