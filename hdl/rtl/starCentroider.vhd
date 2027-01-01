--============================================================================
-- starCentroider - Subpixel centroid of each detected star.
--
--   x = col - (IMAGE_WIDTH-1)/2  + momentX/flux
--   y = row - (IMAGE_HEIGHT-1)/2 + momentY/flux
--
-- The offset is rounded to the nearest LSB. End-of-image entries go through
-- without any calculation, in order with the stars.
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use work.starTrackerPkg.all;

entity starCentroider is
    generic (
        IMAGE_WIDTH  : positive := 2048;
        IMAGE_HEIGHT : positive := 2048
    );
    port (
        clk      : in  std_logic;
        rst      : in  std_logic;
        inValid  : in  std_logic;
        inReady  : out std_logic;
        inData   : in  detectionType;
        outValid : out std_logic;
        outReady : in  std_logic;
        outData  : out centroidType
    );
end entity starCentroider;

architecture rtl of starCentroider is
    constant NUM_BITS : positive := SUM_BITS + COORD_FRAC;

    type stateType is (IDLE, DIVIDE, DELIVER);
    signal state : stateType := IDLE;

    signal held       : detectionType := DETECTION_NONE;
    signal start      : std_logic;
    signal doneX      : std_logic;
    signal numeratorX : unsigned(NUM_BITS-1 downto 0);
    signal numeratorY : unsigned(NUM_BITS-1 downto 0);
    signal quotientX  : unsigned(NUM_BITS-1 downto 0);
    signal quotientY  : unsigned(NUM_BITS-1 downto 0);

    -- |moment| * 2^COORD_FRAC + flux/2, so that the division rounds.
    function roundedNumerator(moment, flux : sumType) return unsigned is
    begin
        return shift_left(resize(unsigned(abs(moment)), NUM_BITS), COORD_FRAC)
               + shift_right(unsigned(flux), 1);
    end function;

    function coordinate(index : indexType; size : positive; negative : std_logic;
                        offset : unsigned) return coordType is
        variable pixelCenter : coordType;
        variable magnitude   : coordType;
    begin
        pixelCenter := shift_left(signed(resize(index, COORD_BITS)), COORD_FRAC)
                       - to_signed((size-1)*2**(COORD_FRAC-1), COORD_BITS);
        magnitude   := signed(resize(offset, COORD_BITS));
        if negative = '1' then
            return pixelCenter - magnitude;
        end if;
        return pixelCenter + magnitude;
    end function;
begin

    inReady    <= '1' when state = IDLE else '0';
    outValid   <= '1' when state = DELIVER else '0';
    start      <= '1' when state = IDLE and inValid = '1' and inData.endOfFrame = '0' else '0';
    numeratorX <= roundedNumerator(inData.momentX, inData.flux);
    numeratorY <= roundedNumerator(inData.momentY, inData.flux);

    -- Both dividers have the same latency, so one done is enough.
    dividerX : entity work.seqDivider
        generic map (NUM_BITS => NUM_BITS, DEN_BITS => SUM_BITS)
        port map (
            clk => clk, rst => rst, start => start,
            numerator => numeratorX, denominator => unsigned(inData.flux),
            busy => open, done => doneX, quotient => quotientX, remainder => open);

    dividerY : entity work.seqDivider
        generic map (NUM_BITS => NUM_BITS, DEN_BITS => SUM_BITS)
        port map (
            clk => clk, rst => rst, start => start,
            numerator => numeratorY, denominator => unsigned(inData.flux),
            busy => open, done => open, quotient => quotientY, remainder => open);

    process (clk)
    begin
        if rising_edge(clk) then
            case state is
                when IDLE =>
                    if inValid = '1' then
                        held <= inData;
                        if inData.endOfFrame = '1' then
                            outData            <= CENTROID_NONE;
                            outData.endOfFrame <= '1';
                            outData.discarded  <= inData.discarded;
                            state              <= DELIVER;
                        else
                            state <= DIVIDE;
                        end if;
                    end if;

                when DIVIDE =>
                    if doneX = '1' then
                        outData      <= CENTROID_NONE;
                        outData.x    <= coordinate(held.col, IMAGE_WIDTH,
                                                   held.momentX(held.momentX'high), quotientX);
                        outData.y    <= coordinate(held.row, IMAGE_HEIGHT,
                                                   held.momentY(held.momentY'high), quotientY);
                        outData.flux <= held.flux;
                        state        <= DELIVER;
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
