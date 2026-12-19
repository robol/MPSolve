#include <mps/mps.h>

/* Public MPSolve headers must not shadow the C++ standard functions. */
#if __cplusplus >= 201103L && (defined(isnan) || defined(isinf))
#error MPSolve must not define isnan or isinf macros in C++
#endif
#include <check.h>
#include "check_implementation.h"

#include <cmath>
#include <iostream>
#include <limits>

/* The classification overloads are standard in C++11 and later. */
#if __cplusplus >= 201103L
START_TEST (floating_point_classification)
{
  const double nan = std::numeric_limits<double>::quiet_NaN ();
  const double inf = std::numeric_limits<double>::infinity ();

  ck_assert_msg (std::isnan (nan), "std::isnan did not recognize NaN");
  ck_assert_msg (!std::isnan (inf), "std::isnan classified infinity as NaN");
  ck_assert_msg (std::isinf (inf) && std::isinf (-inf),
                 "std::isinf did not recognize infinity");
  ck_assert_msg (!std::isinf (nan) && !std::isinf (1.0),
                 "std::isinf classified NaN or a finite value as infinity");
}
END_TEST
#endif

START_TEST (monomial_creation)
{
  mps::formal::Monomial one("1", 0);
  ck_assert_msg (one.coefficientReal() == 1,
	       "Monomial(\"1\", 0) != 1");

  mps::formal::Monomial exp1("1.01e2", 12);
  ck_assert_msg ((exp1.coefficientReal() == 101) && 
	       (exp1.degree() == 12),
	       "Monomial(\"1.01e2\",12) != 101x^12");
	       
}
END_TEST

START_TEST (monomial_floating)
{
  mps::formal::Monomial test("0.25", 0);
  ck_assert_msg (test.coefficientReal() * 4 == 1,
              "Monomial(\"0.25\") != 0.25");
}
END_TEST

START_TEST (monomial_sum)
{
  mps::formal::Monomial one("1", 0);
  mps::formal::Monomial x("2", 1);

  mps::formal::Polynomial p = one + x;
  
  std::cout << p << std::endl;

  ck_assert_msg (p.degree() == 1, 
	       "deg(2x + 1) != 1");
  ck_assert_msg (p[0].coefficientReal() == 1,
	       "2x+1 has constant term different from 1");
  ck_assert_msg (p[1].coefficientReal() == 2,
	       "2x+1 has leading coefficient different from 2");
}
END_TEST

int
main (void)
{
  int number_failed;

  starting_setup ();

  Suite *s = suite_create ("Formal arithmetic");
  TCase *tc_monomials = tcase_create ("Monomial operations");

#if __cplusplus >= 201103L
  tcase_add_test (tc_monomials, floating_point_classification);
#endif

  // Basic operations on list elements
  tcase_add_test (tc_monomials, monomial_creation);
  tcase_add_test (tc_monomials, monomial_sum);
  tcase_add_test (tc_monomials, monomial_floating);

  // Basic operations on lists
  suite_add_tcase (s, tc_monomials);

  SRunner *sr = srunner_create (s);
  srunner_run_all (sr, CK_NORMAL);
  number_failed = srunner_ntests_failed (sr);
  srunner_free (sr);

  return(number_failed != 0);
}

