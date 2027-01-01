--============================================================================
-- unitVector - Direction of a star in the sensor frame, pinhole model.
--
--   u = [x; y; f] / sqrt(x^2 + y^2 + f^2)
--
-- x, y and the focal length f are in pixels with COORD_FRAC fractional bits.
-- The norm keeps NORM_FRAC more bits, so that rounding it down does not show
-- in the result even with short focal lengths. One divider is used three times.
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use work.starTrackerPkg.all;

entity unitVector is
    generic (
        FOCAL_Q10 : positive range 1 to 2**24-1 := 5946770
    );
    port (
        clk      : in  std_logic;
        rst      : in  std_logic;
        inValid  : in  std_logic;
        inReady  : out std_logic;
        inData   : in  centroidType;
        outValid : out std_logic;
        outReady : in  std_logic;
        outData  : out centroidType;
        unitX    : out unitType;
        unitY    : out unitType;
        unitZ    : out unitType
    );
end entity unitVector;

architecture rtl of unitVector is
    constant NORM_FRAC   : positive := 6;
    constant FOCAL_BITS  : positive := 24;
    constant ROOT_BITS   : positive := 31;
    constant SQUARE_BITS : positive := 2*ROOT_BITS;
    constant NUM_BITS    : positive := FOCAL_BITS + UNIT_FRAC + NORM_FRAC + 1;

    constant FOCAL         : unsigned(FOCAL_BITS-1 downto 0) := to_unsigned(FOCAL_Q10, FOCAL_BITS);
    constant FOCAL_SQUARED : unsigned(SQUARE_BITS-1 downto 0) := resize(FOCAL*FOCAL, SQUARE_BITS);

    type stateType is (IDLE, SQUARE, ROOT_START, ROOT_WAIT, DIVIDE_START, DIVIDE_WAIT, DELIVER);
    signal state : stateType := IDLE;

    signal held      : centroidType := CENTROID_NONE;
    signal axis      : natural range 0 to 2 := 0;
    signal squareX   : unsigned(SQUARE_BITS-1 downto 0) := (others => '0');
    signal squareY   : unsigned(SQUARE_BITS-1 downto 0) := (others => '0');
    signal radicand  : unsigned(SQUARE_BITS-1 downto 0);
    signal rootStart : std_logic;
    signal rootDone  : std_logic;
    signal norm      : unsigned(ROOT_BITS-1 downto 0);
    signal divStart  : std_logic;
    signal divDone   : std_logic;
    signal numerator : unsigned(NUM_BITS-1 downto 0);
    signal quotient  : unsigned(NUM_BITS-1 downto 0);
    signal magnitude : unsigned(FOCAL_BITS-1 downto 0);

    function withSign(value : unsigned; negative : std_logic) return unitType is
        variable result : unitType;
    begin
        result := signed(resize(value, UNIT_BITS));
        if negative = '1' then
            return -result;
        end if;
        return result;
    end function;
begin

    inReady   <= '1' when state = IDLE else '0';
    outValid  <= '1' when state = DELIVER else '0';
    outData   <= held;
    rootStart <= '1' when state = ROOT_START else '0';
    divStart  <= '1' when state = DIVIDE_START else '0';

    radicand <= shift_left(squareX + squareY + FOCAL_SQUARED, 2*NORM_FRAC);

    with axis select magnitude <=
        resize(unsigned(abs(held.x)), FOCAL_BITS) when 0,
        resize(unsigned(abs(held.y)), FOCAL_BITS) when 1,
        FOCAL                                     when 2;

    numerator <= shift_left(resize(magnitude, NUM_BITS), UNIT_FRAC+NORM_FRAC)
                 + shift_right(norm, 1);

    squareRoot : entity work.seqSqrt
        generic map (ROOT_BITS => ROOT_BITS)
        port map (
            clk => clk, rst => rst, start => rootStart, radicand => radicand,
            busy => open, done => rootDone, root => norm);

    divider : entity work.seqDivider
        generic map (NUM_BITS => NUM_BITS, DEN_BITS => ROOT_BITS)
        port map (
            clk => clk, rst => rst, start => divStart,
            numerator => numerator, denominator => norm,
            busy => open, done => divDone, quotient => quotient, remainder => open);

    process (clk)
    begin
        if rising_edge(clk) then
            case state is
                when IDLE =>
                    axis <= 0;
                    if inValid = '1' then
                        held <= inData;
                        if inData.endOfFrame = '1' then
                            state <= DELIVER;
                        else
                            state <= SQUARE;
                        end if;
                    end if;

                when SQUARE =>
                    squareX <= resize(unsigned(held.x*held.x), SQUARE_BITS);
                    squareY <= resize(unsigned(held.y*held.y), SQUARE_BITS);
                    state   <= ROOT_START;

                when ROOT_START =>
                    state <= ROOT_WAIT;

                when ROOT_WAIT =>
                    if rootDone = '1' then
                        state <= DIVIDE_START;
                    end if;

                when DIVIDE_START =>
                    state <= DIVIDE_WAIT;

                when DIVIDE_WAIT =>
                    if divDone = '1' then
                        state <= DIVIDE_START;
                        case axis is
                            when 0 =>
                                unitX <= withSign(quotient, held.x(held.x'high));
                                axis  <= 1;
                            when 1 =>
                                unitY <= withSign(quotient, held.y(held.y'high));
                                axis  <= 2;
                            when 2 =>
                                unitZ <= withSign(quotient, '0');
                                state <= DELIVER;
                        end case;
                    end if;

                when DELIVER =>
                    if outReady = '1' then
                        state <= IDLE;
                    end if;
            end case;

            if rst = '1' then
                state <= IDLE;
            end if;
        end if;
    end process;

end architecture rtl;
