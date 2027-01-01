--============================================================================
-- starTestPkg - Synthetic images and random numbers for the testbenches.
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use ieee.math_real.all;
use work.starTrackerPkg.all;

package starTestPkg is

    type realImageType is array (natural range <>, natural range <>) of real;  -- (row, column)
    type realImagePtr is access realImageType;

    type randomType is protected
        procedure seed(value : positive);
        impure function uniformReal return real;
        impure function gaussian return real;
        impure function bits(count : positive) return unsigned;
    end protected randomType;

    -- Add a star of the given total flux. The position is relative to the
    -- detector center. The Gaussian is integrated over the area of each pixel.
    procedure addStar(image : inout realImagePtr; x, y, flux, sigma : real);

    function toPixel(value : real) return pixelType;
    function coordToReal(value : coordType) return real;
    function unitToReal(value : unitType) return real;

end package starTestPkg;

package body starTestPkg is

    type randomType is protected body
        variable s1 : positive := 1;
        variable s2 : positive := 1;
        variable spare      : real := 0.0;
        variable spareValid : boolean := false;

        procedure seed(value : positive) is
            variable unused : real;
        begin
            s1 := value;
            s2 := 7919*value + 1;
            spareValid := false;
            for i in 1 to 20 loop
                uniform(s1, s2, unused);
            end loop;
        end procedure;

        impure function uniformReal return real is
            variable u : real;
        begin
            uniform(s1, s2, u);
            return u;
        end function;

        impure function gaussian return real is
            variable radius, angle : real;
        begin
            if spareValid then
                spareValid := false;
                return spare;
            end if;
            radius := sqrt(-2.0*log(uniformReal));
            angle  := MATH_2_PI*uniformReal;
            spare  := radius*sin(angle);
            spareValid := true;
            return radius*cos(angle);
        end function;

        impure function bits(count : positive) return unsigned is
            variable result : unsigned(count-1 downto 0);
        begin
            for i in result'range loop
                result(i) := '1' when uniformReal < 0.5 else '0';
            end loop;
            return result;
        end function;
    end protected body randomType;

    -- Abramowitz and Stegun 7.1.26, absolute error below 1.5e-7.
    function erf(x : real) return real is
        constant t : real := 1.0/(1.0 + 0.3275911*abs(x));
        constant p : real := t*(0.254829592 + t*(-0.284496736 + t*(1.421413741
                             + t*(-1.453152027 + t*1.061405429))));
        constant y : real := 1.0 - p*exp(-x*x);
    begin
        if x < 0.0 then
            return -y;
        end if;
        return y;
    end function;

    procedure addStar(image : inout realImagePtr; x, y, flux, sigma : real) is
        constant H       : natural := image'length(1);
        constant W       : natural := image'length(2);
        constant colReal : real := x + real(W-1)/2.0;
        constant rowReal : real := y + real(H-1)/2.0;
        constant REACH   : natural := 6;
        constant scale   : real := 1.0/(sigma*MATH_SQRT_2);
        variable colC, rowC : integer;
        variable shareX, shareY : real;
    begin
        colC := integer(round(colReal));
        rowC := integer(round(rowReal));
        for r in rowC-REACH to rowC+REACH loop
            next when r < 0 or r > H-1;
            shareY := 0.5*(erf((real(r)-rowReal+0.5)*scale) - erf((real(r)-rowReal-0.5)*scale));
            for c in colC-REACH to colC+REACH loop
                next when c < 0 or c > W-1;
                shareX := 0.5*(erf((real(c)-colReal+0.5)*scale) - erf((real(c)-colReal-0.5)*scale));
                image(r, c) := image(r, c) + flux*shareX*shareY;
            end loop;
        end loop;
    end procedure;

    function toPixel(value : real) return pixelType is
        constant FULL : real := real(2**PIXEL_BITS-1);
    begin
        return to_unsigned(integer(round(realmin(realmax(value, 0.0), FULL))), PIXEL_BITS);
    end function;

    function coordToReal(value : coordType) return real is
    begin
        return real(to_integer(value))/2.0**COORD_FRAC;
    end function;

    function unitToReal(value : unitType) return real is
    begin
        return real(to_integer(value))/2.0**UNIT_FRAC;
    end function;

end package body starTestPkg;
