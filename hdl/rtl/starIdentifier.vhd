--============================================================================
-- starIdentifier - Recognize the stars of an image without a known attitude.
--
-- The angle between two stars does not depend on the attitude. That is enough
-- to find them in a catalog of guide stars:
--   1. Keep the MAX_STARS brightest stars of the image.
--   2. For each star, measure its angle with every other one and look for the
--      catalog pairs with the same angle. Each pair votes for its two stars.
--      The catalog star with most votes is the candidate.
--   3. Check the candidates against each other. A star is accepted when its
--      angles with at least MIN_MATCHES others agree with the catalog, so
--      planets, satellites and wrong candidates are left out.
--
-- Angles are compared by their cosine. With a fixed tolerance in the cosine,
-- the number of catalog pairs that fit does not depend on the angle.
--
-- starValid marks each star of the image and frameDone its end. The stars of
-- the next image can arrive while this one is being identified. If an image
-- ends before the previous one is finished, it is not identified and skipped
-- is high for one clock.
--
-- Accepted stars leave with a valid/ready handshake, brightest first. Then
-- identDone is high for one clock with their number. identSolved tells whether
-- they are enough to trust the result.
--
-- The memories come from exportGuideCatalog.m. Simulate and synthesize from
-- the hdl folder, or change the file names.
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use std.textio.all;
use ieee.std_logic_textio.all;
use work.starTrackerPkg.all;
use work.guideCatalogPkg.all;

entity starIdentifier is
    generic (
        MAX_STARS     : positive range 4 to 32 := 16;
        MIN_MATCHES   : positive := 4;
        COS_TOLERANCE : positive := 115;  -- 22 fractional bits: 2.7e-5
        STAR_FILE     : string   := "data/guideStars.mem";
        PAIR_FILE     : string   := "data/guidePairs.mem"
    );
    port (
        clk         : in  std_logic;
        rst         : in  std_logic;

        starValid   : in  std_logic;
        starFlux    : in  sumType;
        starUnitX   : in  unitType;
        starUnitY   : in  unitType;
        starUnitZ   : in  unitType;
        frameDone   : in  std_logic;
        skipped     : out std_logic;

        identValid  : out std_logic;
        identReady  : in  std_logic;
        identHip    : out hipType;
        identUnitX  : out unitType;
        identUnitY  : out unitType;
        identUnitZ  : out unitType;
        identDone   : out std_logic;
        identSolved : out std_logic;
        identCount  : out unsigned(5 downto 0)
    );
end entity starIdentifier;

architecture rtl of starIdentifier is
    constant STAR_WORD : positive := 92;  -- HIP (20), x, y, z (24 each)
    constant PAIR_WORD : positive := 48;  -- cosine (24), two star indices (12 each)
    constant VOTE_BITS : positive := 6;

    type starRomType is array (0 to GUIDE_STARS-1) of std_logic_vector(STAR_WORD-1 downto 0);
    type pairRomType is array (0 to GUIDE_PAIRS-1) of std_logic_vector(PAIR_WORD-1 downto 0);
    type voteRamType is array (0 to GUIDE_STARS-1) of unsigned(VOTE_BITS-1 downto 0);

    impure function loadStars return starRomType is
        file source     : text open read_mode is STAR_FILE;
        variable row    : line;
        variable result : starRomType;
    begin
        for i in result'range loop
            readline(source, row);
            hread(row, result(i));
        end loop;
        return result;
    end function;

    impure function loadPairs return pairRomType is
        file source     : text open read_mode is PAIR_FILE;
        variable row    : line;
        variable result : pairRomType;
    begin
        for i in result'range loop
            readline(source, row);
            hread(row, result(i));
        end loop;
        return result;
    end function;

    constant starRom : starRomType := loadStars;
    constant pairRom : pairRomType := loadPairs;
    signal voteRam : voteRamType := (others => (others => '0'));

    subtype guideIndexType is natural range 0 to GUIDE_STARS-1;
    subtype slotType is natural range 0 to MAX_STARS-1;

    signal starAddress : guideIndexType := 0;
    signal starWord    : std_logic_vector(STAR_WORD-1 downto 0) := (others => '0');
    signal pairAddress : natural range 0 to GUIDE_PAIRS-1 := 0;
    signal pairWord    : std_logic_vector(PAIR_WORD-1 downto 0) := (others => '0');
    signal voteAddress : guideIndexType := 0;
    signal voteWrite   : std_logic := '0';
    signal voteData    : unsigned(VOTE_BITS-1 downto 0) := (others => '0');
    signal voteWord    : unsigned(VOTE_BITS-1 downto 0) := (others => '0');

    type vectorType is record
        x, y, z : unitType;
    end record;
    constant VECTOR_NONE : vectorType := (others => (others => '0'));
    type vectorListType is array (0 to MAX_STARS-1) of vectorType;
    type fluxListType is array (0 to MAX_STARS-1) of sumType;
    type hipListType is array (0 to MAX_STARS-1) of hipType;
    type indexListType is array (0 to MAX_STARS-1) of guideIndexType;
    type matchListType is array (0 to MAX_STARS-1) of natural range 0 to MAX_STARS;

    -- Brightest stars of the image that is arriving, by decreasing flux.
    signal newFlux   : fluxListType := (others => (others => '0'));
    signal newVector : vectorListType := (others => VECTOR_NONE);
    signal newCount  : natural range 0 to MAX_STARS := 0;

    -- Image that is being identified.
    signal measured    : vectorListType := (others => VECTOR_NONE);
    signal count       : natural range 0 to MAX_STARS := 0;
    signal catalog     : vectorListType := (others => VECTOR_NONE);
    signal hip         : hipListType := (others => (others => '0'));
    signal candidate   : indexListType := (others => 0);
    signal matches     : matchListType := (others => 0);

    type stateType is (IDLE, CLEAR_VOTES, NEXT_PAIR, MULTIPLY, ADD,
                       SEARCH, SEARCH_WAIT, SEARCH_TEST, WALK_WAIT, WALK_TEST,
                       VOTE_WAIT, VOTE_WRITE, VOTE_NEXT, NEXT_OTHER, SCAN, SCAN_LAST,
                       LOAD_WAIT, LOAD, VERIFY, DELIVER, WAIT_READY, FINISH);
    signal state     : stateType := IDLE;
    signal verifying : boolean := false;

    signal star  : slotType := 0;  -- star being identified
    signal other : slotType := 0;  -- second star of the pair

    subtype productType is signed(2*UNIT_BITS-1 downto 0);
    type productListType is array (0 to 2) of productType;
    signal measuredProduct : productListType := (others => (others => '0'));
    signal catalogProduct  : productListType := (others => (others => '0'));
    signal measuredCosine  : unitType := (others => '0');
    signal catalogCosine   : unitType := (others => '0');

    signal low, high : natural range 0 to GUIDE_PAIRS := 0;
    signal second    : boolean := false;  -- second star of a catalog pair

    signal scanned   : natural range 0 to GUIDE_STARS := 0;
    signal bestVotes : unsigned(VOTE_BITS-1 downto 0) := (others => '0');
    signal accepted  : natural range 0 to MAX_STARS := 0;

    function multiply3(a, b : vectorType) return productListType is
    begin
        return (a.x*b.x, a.y*b.y, a.z*b.z);
    end function;

    function roundedSum(p : productListType) return unitType is
        constant HALF : productType := to_signed(2**(UNIT_FRAC-1), productType'length);
    begin
        return resize(shift_right(p(0) + p(1) + p(2) + HALF, UNIT_FRAC), UNIT_BITS);
    end function;
begin

    identUnitX <= measured(star).x;
    identUnitY <= measured(star).y;
    identUnitZ <= measured(star).z;
    identHip   <= hip(star);
    identValid <= '1' when state = WAIT_READY else '0';

    memories : process (clk)
    begin
        if rising_edge(clk) then
            starWord <= starRom(starAddress);
            pairWord <= pairRom(pairAddress);
            voteWord <= voteRam(voteAddress);
            if voteWrite = '1' then
                voteRam(voteAddress) <= voteData;
            end if;
        end if;
    end process memories;

    -- Ordered insertion. Each place keeps its star, takes the one before it or
    -- takes the new one.
    brightest : process (clk)
        variable here, before : boolean;
    begin
        if rising_edge(clk) then
            if starValid = '1' then
                before := false;
                for i in 0 to MAX_STARS-1 loop
                    here := i >= newCount or starFlux > newFlux(i);
                    if here and not before then
                        newFlux(i)   <= starFlux;
                        newVector(i) <= (starUnitX, starUnitY, starUnitZ);
                    elsif here and i > 0 then
                        newFlux(i)   <= newFlux(i-1);
                        newVector(i) <= newVector(i-1);
                    end if;
                    before := here;
                end loop;
                if newCount < MAX_STARS then
                    newCount <= newCount + 1;
                end if;
            end if;
            if rst = '1' or frameDone = '1' then
                newCount <= 0;
            end if;
        end if;
    end process brightest;

    control : process (clk)
        variable middle     : natural range 0 to GUIDE_PAIRS;
        variable pairCosine : signed(UNIT_BITS downto 0);
        variable difference : signed(UNIT_BITS downto 0);
    begin
        if rising_edge(clk) then
            voteWrite <= '0';
            identDone <= '0';
            skipped   <= '0';
            pairCosine := resize(signed(pairWord(PAIR_WORD-1 downto 24)), UNIT_BITS+1);

            case state is
                when IDLE =>
                    star      <= 0;
                    accepted  <= 0;
                    matches   <= (others => 0);
                    verifying <= false;
                    scanned   <= 0;
                    if frameDone = '1' then
                        measured <= newVector;
                        count    <= newCount;
                        if newCount > MIN_MATCHES then
                            state <= CLEAR_VOTES;
                        else
                            identDone   <= '1';
                            identSolved <= '0';
                            identCount  <= (others => '0');
                        end if;
                    end if;

                -- Votes for one star of the image.
                when CLEAR_VOTES =>
                    voteAddress <= scanned;
                    voteData    <= (others => '0');
                    voteWrite   <= '1';
                    if scanned = GUIDE_STARS-1 then
                        scanned <= 0;
                        other   <= 0;
                        state   <= NEXT_PAIR;
                    else
                        scanned <= scanned + 1;
                    end if;

                when NEXT_PAIR =>
                    if other = star then
                        state <= NEXT_OTHER;
                    else
                        state <= MULTIPLY;
                    end if;

                when MULTIPLY =>
                    measuredProduct <= multiply3(measured(star), measured(other));
                    catalogProduct  <= multiply3(catalog(star), catalog(other));
                    state           <= ADD;

                when ADD =>
                    measuredCosine <= roundedSum(measuredProduct);
                    catalogCosine  <= roundedSum(catalogProduct);
                    low            <= 0;
                    high           <= GUIDE_PAIRS;
                    if verifying then
                        state <= VERIFY;
                    else
                        state <= SEARCH;
                    end if;

                -- Binary search of the first pair inside the tolerance.
                when SEARCH =>
                    if low = high then
                        if low = GUIDE_PAIRS then
                            state <= NEXT_OTHER;
                        else
                            pairAddress <= low;
                            state       <= WALK_WAIT;
                        end if;
                    else
                        pairAddress <= (low + high)/2;
                        state       <= SEARCH_WAIT;
                    end if;

                when SEARCH_WAIT =>
                    state <= SEARCH_TEST;

                when SEARCH_TEST =>
                    middle := pairAddress;
                    if pairCosine < resize(measuredCosine, UNIT_BITS+1) - COS_TOLERANCE then
                        low <= middle + 1;
                    else
                        high <= middle;
                    end if;
                    state <= SEARCH;

                when WALK_WAIT =>
                    state <= WALK_TEST;

                when WALK_TEST =>
                    second <= false;
                    if pairCosine > resize(measuredCosine, UNIT_BITS+1) + COS_TOLERANCE then
                        state <= NEXT_OTHER;
                    else
                        voteAddress <= to_integer(unsigned(pairWord(23 downto 12)));
                        state       <= VOTE_WAIT;
                    end if;

                when VOTE_WAIT =>
                    state <= VOTE_WRITE;

                when VOTE_WRITE =>
                    -- voteAddress does not move until the write is done.
                    voteWrite <= '1';
                    if voteWord = (voteWord'range => '1') then
                        voteData <= voteWord;
                    else
                        voteData <= voteWord + 1;
                    end if;
                    state <= VOTE_NEXT;

                when VOTE_NEXT =>
                    second <= true;
                    if not second then
                        voteAddress <= to_integer(unsigned(pairWord(11 downto 0)));
                        state       <= VOTE_WAIT;
                    elsif pairAddress = GUIDE_PAIRS-1 then
                        state <= NEXT_OTHER;
                    else
                        pairAddress <= pairAddress + 1;
                        state       <= WALK_WAIT;
                    end if;

                when NEXT_OTHER =>
                    if other < count-1 then
                        other <= other + 1;
                        state <= NEXT_PAIR;
                    elsif not verifying then
                        voteAddress     <= 0;
                        scanned         <= 0;
                        bestVotes       <= (others => '0');
                        candidate(star) <= 0;
                        state           <= SCAN;
                    elsif star < count-1 then
                        star  <= star + 1;
                        other <= 0;
                        state <= NEXT_PAIR;
                    else
                        star  <= 0;
                        state <= DELIVER;
                    end if;

                -- Most voted catalog star. voteWord belongs to the star
                -- before scanned.
                when SCAN =>
                    if scanned < GUIDE_STARS-1 then
                        voteAddress <= scanned + 1;
                    end if;
                    if scanned > 0 and voteWord > bestVotes then
                        bestVotes       <= voteWord;
                        candidate(star) <= scanned - 1;
                    end if;
                    if scanned = GUIDE_STARS then
                        state <= SCAN_LAST;
                    else
                        scanned <= scanned + 1;
                    end if;

                when SCAN_LAST =>
                    starAddress <= candidate(star);
                    state       <= LOAD_WAIT;

                when LOAD_WAIT =>
                    state <= LOAD;

                when LOAD =>
                    hip(star)     <= unsigned(starWord(STAR_WORD-4 downto 72));
                    catalog(star) <= (signed(starWord(71 downto 48)),
                                      signed(starWord(47 downto 24)),
                                      signed(starWord(23 downto 0)));
                    scanned <= 0;
                    if star < count-1 then
                        star  <= star + 1;
                        state <= CLEAR_VOTES;
                    else
                        star      <= 0;
                        other     <= 0;
                        verifying <= true;
                        state     <= NEXT_PAIR;
                    end if;

                -- Agreement between the candidates of two stars.
                when VERIFY =>
                    difference := abs(resize(measuredCosine, UNIT_BITS+1)
                                      - resize(catalogCosine, UNIT_BITS+1));
                    if difference <= COS_TOLERANCE and candidate(star) /= candidate(other) then
                        matches(star) <= matches(star) + 1;
                    end if;
                    state <= NEXT_OTHER;

                when DELIVER =>
                    if matches(star) >= MIN_MATCHES then
                        accepted <= accepted + 1;
                        state    <= WAIT_READY;
                    elsif star < count-1 then
                        star <= star + 1;
                    else
                        state <= FINISH;
                    end if;

                when WAIT_READY =>
                    if identReady = '1' then
                        if star < count-1 then
                            star  <= star + 1;
                            state <= DELIVER;
                        else
                            state <= FINISH;
                        end if;
                    end if;

                when FINISH =>
                    identDone   <= '1';
                    identCount  <= to_unsigned(accepted, identCount'length);
                    identSolved <= '1' when accepted > MIN_MATCHES else '0';
                    state       <= IDLE;
            end case;

            if frameDone = '1' and state /= IDLE then
                skipped <= '1';
            end if;
            if rst = '1' then
                state     <= IDLE;
                skipped   <= '0';
                identDone <= '0';
            end if;
        end if;
    end process control;

end architecture rtl;
