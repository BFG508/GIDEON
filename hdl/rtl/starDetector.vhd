--============================================================================
-- starDetector - Find stars in the sliding window and add up their light.
--
-- A star is a window whose center
--   - exceeds the background by more than threshold,
--   - is the local maximum. It must be greater than the pixels already read
--     and not less than the later ones, so two equal pixels give one star,
--   - has at least minPixels pixels above the threshold in the window, itself
--     included, which rejects isolated hot pixels.
--
-- The sums use the signed difference with the background. Clipping negative
-- values to zero would pull the centroid of faint stars to the window center.
--
-- A star whose centroid would fall a whole pixel or more away from its maximum
-- is not a clean star image. It is not delivered, and rejected is high for one
-- clock instead.
--
-- frameEnd leaves one clock after the last possible star of the image.
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use work.starTrackerPkg.all;

entity starDetector is
    port (
        clk         : in  std_logic;
        rst         : in  std_logic;
        background  : in  pixelType;
        threshold   : in  pixelType;
        minPixels   : in  unsigned(4 downto 0);
        windowValid : in  std_logic;
        window      : in  windowType;
        centerCol   : in  indexType;
        centerRow   : in  indexType;
        frameEndIn  : in  std_logic;
        starValid   : out std_logic;
        rejected    : out std_logic;
        star        : out detectionType;
        frameEndOut : out std_logic
    );
end entity starDetector;

architecture rtl of starDetector is
    constant C : natural := WINDOW_RADIUS;

    subtype differenceType is signed(PIXEL_BITS downto 0);
    type differenceWindowType is array (0 to WINDOW_SIZE-1, 0 to WINDOW_SIZE-1) of differenceType;
    type litWindowType is array (0 to WINDOW_SIZE-1, 0 to WINDOW_SIZE-1) of std_logic;
    type lineSumType is array (0 to WINDOW_SIZE-1) of sumType;
    type indexPipeType is array (1 to 4) of indexType;

    signal litLevel   : unsigned(PIXEL_BITS downto 0) := (others => '1');
    signal candidate  : windowType := (others => (others => (others => '0')));
    signal difference : differenceWindowType := (others => (others => (others => '0')));
    signal lit        : litWindowType := (others => (others => '0'));
    signal colSum     : lineSumType := (others => (others => '0'));
    signal rowSum     : lineSumType := (others => (others => '0'));
    signal flux       : sumType := (others => '0');
    signal momentX    : sumType := (others => '0');
    signal momentY    : sumType := (others => '0');

    signal peak     : std_logic_vector(1 to 4) := (others => '0');
    signal frameEnd : std_logic_vector(1 to 5) := (others => '0');
    signal col      : indexPipeType := (others => (others => '0'));
    signal row      : indexPipeType := (others => (others => '0'));

    function isLocalMaximum(w : windowType) return boolean is
    begin
        for r in 0 to WINDOW_SIZE-1 loop
            for k in 0 to WINDOW_SIZE-1 loop
                if r < C or (r = C and k < C) then
                    if w(r, k) >= w(C, C) then
                        return false;
                    end if;
                elsif w(r, k) > w(C, C) then
                    return false;
                end if;
            end loop;
        end loop;
        return true;
    end function;
begin

    frameEndOut <= frameEnd(5) when rising_edge(clk);

    -- Each stage after the first one works only when it has a candidate.
    process (clk)
        variable litCount : natural range 0 to WINDOW_SIZE*WINDOW_SIZE;
        variable sumC     : sumType;
        variable sumR     : sumType;
    begin
        if rising_edge(clk) then
            litLevel <= resize(background, PIXEL_BITS+1) + threshold;

            -- Stage 1: threshold and local maximum.
            peak(1) <= '0';
            if windowValid = '1' and window(C, C) > litLevel then
                if isLocalMaximum(window) then
                    peak(1)   <= '1';
                    candidate <= window;
                end if;
            end if;

            -- Stage 2: remove the background and mark the lit pixels.
            peak(2) <= peak(1);
            if peak(1) = '1' then
                for r in 0 to WINDOW_SIZE-1 loop
                    for k in 0 to WINDOW_SIZE-1 loop
                        difference(r, k) <= signed('0' & candidate(r, k)) - signed('0' & background);
                        if candidate(r, k) > litLevel then
                            lit(r, k) <= '1';
                        else
                            lit(r, k) <= '0';
                        end if;
                    end loop;
                end loop;
            end if;

            -- Stage 3: sums of each row and column, and number of lit pixels.
            peak(3) <= '0';
            if peak(2) = '1' then
                litCount := 0;
                for i in 0 to WINDOW_SIZE-1 loop
                    sumC := (others => '0');
                    sumR := (others => '0');
                    for j in 0 to WINDOW_SIZE-1 loop
                        sumC := sumC + difference(j, i);
                        sumR := sumR + difference(i, j);
                        if lit(i, j) = '1' then
                            litCount := litCount + 1;
                        end if;
                    end loop;
                    colSum(i) <= sumC;
                    rowSum(i) <= sumR;
                end loop;
                if litCount >= to_integer(minPixels) then
                    peak(3) <= '1';
                end if;
            end if;

            -- Stage 4: flux and first moments about the center pixel.
            peak(4) <= peak(3);
            if peak(3) = '1' then
                flux    <= colSum(0) + colSum(1) + colSum(2) + colSum(3) + colSum(4);
                momentX <= shift_left(colSum(4) - colSum(0), 1) + (colSum(3) - colSum(1));
                momentY <= shift_left(rowSum(4) - rowSum(0), 1) + (rowSum(3) - rowSum(1));
            end if;

            -- Stage 5: shape check. It also guarantees a positive flux.
            starValid <= '0';
            rejected  <= '0';
            if peak(4) = '1' then
                if abs(momentX) < flux and abs(momentY) < flux then
                    starValid <= '1';
                else
                    rejected  <= '1';
                end if;
                star         <= DETECTION_NONE;
                star.col     <= col(4);
                star.row     <= row(4);
                star.flux    <= flux;
                star.momentX <= momentX;
                star.momentY <= momentY;
            end if;

            col      <= centerCol & col(1 to 3);
            row      <= centerRow & row(1 to 3);
            frameEnd <= frameEndIn & frameEnd(1 to 4);

            if rst = '1' then
                peak      <= (others => '0');
                frameEnd  <= (others => '0');
                starValid <= '0';
                rejected  <= '0';
            end if;
        end if;
    end process;

end architecture rtl;
