!> @brief Smoothing and saturation functions
!!
!! The procedures are implemented in Rust (rust/mf6-core/src/smoothing.rs).
!<
module SmoothingModule
  use KindModule, only: DP
  implicit none
  private
  public :: sSCurve, sCubicLinear, sRamp, sCubic, sLinear, sQuadratic, &
            sChSmooth, sLinearSaturation, sCubicSaturation, &
            sQuadraticSaturation, svanGenuchtenSaturation, &
            sQuadraticSaturationDerivative, sQSaturation, &
            sQSaturationDerivative, sSlope, sSlopeDerivative, sQuadratic0sp, &
            sQuadratic0spDerivative, sQuadraticSlope, sQuadraticSlopeDerivative

  interface

    !> @brief S curve between x = 0 and x = range
    !<
    subroutine sSCurve(x, range, dydx, y) bind(C, name='mf6rs_sscurve')
      import DP
      real(DP), intent(in) :: x
      real(DP), intent(in) :: range
      real(DP), intent(inout) :: dydx
      real(DP), intent(inout) :: y
    end subroutine sSCurve

    !> @brief S curve with unit slope at x = range
    !<
    subroutine sCubicLinear(x, range, dydx, y) bind(C, name='mf6rs_scubiclinear')
      import DP
      real(DP), intent(in) :: x
      real(DP), intent(in) :: range
      real(DP), intent(inout) :: dydx
      real(DP), intent(inout) :: y
    end subroutine sCubicLinear

    !> @brief Smoothed ramp, a C1 approximation of max(x, 0)
    !<
    subroutine sRamp(x, range, dydx, y) bind(C, name='mf6rs_sramp')
      import DP
      real(DP), intent(in) :: x
      real(DP), intent(in) :: range
      real(DP), intent(inout) :: dydx
      real(DP), intent(inout) :: y
    end subroutine sRamp

    !> @brief Cubic smoothing between 0 and 1; clamps x and range
    !<
    subroutine sCubic(x, range, dydx, y) bind(C, name='mf6rs_scubic')
      import DP
      real(DP), intent(inout) :: x
      real(DP), intent(inout) :: range
      real(DP), intent(inout) :: dydx
      real(DP), intent(inout) :: y
    end subroutine sCubic

    !> @brief Linear smoothing between 0 and 1; clamps x and range
    !<
    subroutine sLinear(x, range, dydx, y) bind(C, name='mf6rs_slinear')
      import DP
      real(DP), intent(inout) :: x
      real(DP), intent(inout) :: range
      real(DP), intent(inout) :: dydx
      real(DP), intent(inout) :: y
    end subroutine sLinear

    !> @brief Quadratic smoothing between 0 and 1; clamps x and range
    !<
    subroutine sQuadratic(x, range, dydx, y) bind(C, name='mf6rs_squadratic')
      import DP
      real(DP), intent(inout) :: x
      real(DP), intent(inout) :: range
      real(DP), intent(inout) :: dydx
      real(DP), intent(inout) :: y
    end subroutine sQuadratic

    !> @brief Smooth channel variables during channel drying
    !<
    subroutine sChSmooth(d, smooth, dwdh) bind(C, name='mf6rs_schsmooth')
      import DP
      real(DP), intent(in) :: d
      real(DP), intent(inout) :: smooth
      real(DP), intent(inout) :: dwdh
    end subroutine sChSmooth

    !> @brief Linear saturation between bot and top
    !<
    function sLinearSaturation(top, bot, x) result(y) &
      bind(C, name='mf6rs_slinearsaturation')
      import DP
      real(DP) :: y
      real(DP), intent(in) :: top
      real(DP), intent(in) :: bot
      real(DP), intent(in) :: x
    end function sLinearSaturation

    !> @brief Cubic saturation between bot and top
    !<
    function sCubicSaturation(top, bot, x, eps) result(y) &
      bind(C, name='mf6rs_scubicsaturation')
      import DP
      real(DP) :: y
      real(DP), intent(in) :: top
      real(DP), intent(in) :: bot
      real(DP), intent(in) :: x
      real(DP), intent(in), optional :: eps
    end function sCubicSaturation

    !> @brief Quadratic saturation between bot and top
    !<
    function sQuadraticSaturation(top, bot, x, eps) result(y) &
      bind(C, name='mf6rs_squadraticsaturation')
      import DP
      real(DP) :: y
      real(DP), intent(in) :: top
      real(DP), intent(in) :: bot
      real(DP), intent(in) :: x
      real(DP), optional, intent(in) :: eps
    end function sQuadraticSaturation

    !> @brief van Genuchten saturation between 0 and 1
    !<
    function svanGenuchtenSaturation(top, bot, x, alpha, beta, sr) result(y) &
      bind(C, name='mf6rs_svangenuchtensaturation')
      import DP
      real(DP) :: y
      real(DP), intent(in) :: top
      real(DP), intent(in) :: bot
      real(DP), intent(in) :: x
      real(DP), intent(in) :: alpha
      real(DP), intent(in) :: beta
      real(DP), intent(in) :: sr
    end function svanGenuchtenSaturation

    !> @brief Derivative of the quadratic saturation function
    !<
    function sQuadraticSaturationDerivative(top, bot, x, eps) result(y) &
      bind(C, name='mf6rs_squadraticsaturationderivative')
      import DP
      real(DP) :: y
      real(DP), intent(in) :: top
      real(DP), intent(in) :: bot
      real(DP), intent(in) :: x
      real(DP), optional, intent(in) :: eps
    end function sQuadraticSaturationDerivative

    !> @brief Cubic saturation with coefficients c1 and c2
    !<
    function sQSaturation(top, bot, x, c1, c2) result(y) &
      bind(C, name='mf6rs_sqsaturation')
      import DP
      real(DP) :: y
      real(DP), intent(in) :: top
      real(DP), intent(in) :: bot
      real(DP), intent(in) :: x
      real(DP), intent(in), optional :: c1
      real(DP), intent(in), optional :: c2
    end function sQSaturation

    !> @brief Derivative of sQSaturation
    !<
    function sQSaturationDerivative(top, bot, x, c1, c2) result(y) &
      bind(C, name='mf6rs_sqsaturationderivative')
      import DP
      real(DP) :: y
      real(DP), intent(in) :: top
      real(DP), intent(in) :: bot
      real(DP), intent(in) :: x
      real(DP), intent(in), optional :: c1
      real(DP), intent(in), optional :: c2
    end function sQSaturationDerivative

    !> @brief Hyperbolic smoothing of a slope change at xi
    !<
    function sSlope(x, xi, yi, sm, sp, ta) result(y) bind(C, name='mf6rs_sslope')
      import DP
      real(DP) :: y
      real(DP), intent(in) :: x
      real(DP), intent(in) :: xi
      real(DP), intent(in) :: yi
      real(DP), intent(in) :: sm
      real(DP), intent(in) :: sp
      real(DP), optional, intent(in) :: ta
    end function sSlope

    !> @brief Derivative of sSlope
    !<
    function sSlopeDerivative(x, xi, sm, sp, ta) result(y) &
      bind(C, name='mf6rs_sslopederivative')
      import DP
      real(DP) :: y
      real(DP), intent(in) :: x
      real(DP), intent(in) :: xi
      real(DP), intent(in) :: sm
      real(DP), intent(in) :: sp
      real(DP), optional, intent(in) :: ta
    end function sSlopeDerivative

    !> @brief Quadratic smoothing of max(x, xi)
    !<
    function sQuadratic0sp(x, xi, tomega) result(y) &
      bind(C, name='mf6rs_squadratic0sp')
      import DP
      real(DP) :: y
      real(DP), intent(in) :: x
      real(DP), intent(in) :: xi
      real(DP), optional, intent(in) :: tomega
    end function sQuadratic0sp

    !> @brief Derivative of sQuadratic0sp
    !<
    function sQuadratic0spDerivative(x, xi, tomega) result(y) &
      bind(C, name='mf6rs_squadratic0spderivative')
      import DP
      real(DP) :: y
      real(DP), intent(in) :: x
      real(DP), intent(in) :: xi
      real(DP), optional, intent(in) :: tomega
    end function sQuadratic0spDerivative

    !> @brief Quadratic smoothing of a slope change at xi
    !<
    function sQuadraticSlope(x, xi, yi, sm, sp, tomega) result(y) &
      bind(C, name='mf6rs_squadraticslope')
      import DP
      real(DP) :: y
      real(DP), intent(in) :: x
      real(DP), intent(in) :: xi
      real(DP), intent(in) :: yi
      real(DP), intent(in) :: sm
      real(DP), intent(in) :: sp
      real(DP), optional, intent(in) :: tomega
    end function sQuadraticSlope

    !> @brief Derivative of sQuadraticSlope
    !<
    function sQuadraticSlopeDerivative(x, xi, sm, sp, tomega) result(y) &
      bind(C, name='mf6rs_squadraticslopederivative')
      import DP
      real(DP) :: y
      real(DP), intent(in) :: x
      real(DP), intent(in) :: xi
      real(DP), intent(in) :: sm
      real(DP), intent(in) :: sp
      real(DP), optional, intent(in) :: tomega
    end function sQuadraticSlopeDerivative

  end interface

end module SmoothingModule
