--============================================================================
-- tbStarTracker - Functional tests of starTrackerTop with small images.
--
-- A reference model in the testbench looks for the stars in the same pixels
-- and calculates them in floating point. Each star of the design must match
-- it in order, flux, centroid (half an LSB) and unit vector (one LSB).
--
-- Some images also state how many stars they must give, so that an error
-- shared by the design and the reference model is not missed.
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use ieee.math_real.all;
use work.starTrackerPkg.all;
use work.starTestPkg.all;

entity tbStarTracker is
end entity tbStarTracker;

architecture sim of tbStarTracker is
    constant W          : positive := 80;
    constant H          : positive := 64;
    constant FOCAL_Q10  : positive := 300000;  -- short, so that the angles are large
    constant FIFO_DEPTH : positive := 8;
    constant BACKGROUND : natural := 100;
    constant THRESHOLD  : natural := 20;
    constant MIN_PIXELS : natural := 3;
    constant SIGMA      : real := 0.7;
    constant MAX_STARS  : positive := 500;

    signal clk      : std_logic := '0';
    signal rst      : std_logic := '1';
    signal finished : boolean := false;

    signal pixelValid, pixelSof : std_logic := '0';
    signal pixelData : pixelType := (others => '0');
    signal starValid, starReady : std_logic := '0';
    signal starX, starY : coordType;
    signal starFlux : sumType;
    signal unitX, unitY, unitZ : unitType;
    signal frameDone : std_logic;
    signal frameStars, frameDiscarded : countType;

    type readyModeType is (ALWAYS_READY, RANDOM_READY, NEVER_READY);
    signal readyMode : readyModeType := ALWAYS_READY;

    type starType is record
        x, y, flux : real;
        ux, uy, uz : integer;
    end record;
    type starListType is array (1 to MAX_STARS) of starType;

    type boardType is protected
        procedure clear;
        procedure add(star : starType);
        procedure dropFirst(amount : natural);
        impure function count return natural;
        impure function get(index : positive) return starType;
    end protected boardType;

    type boardType is protected body
        variable stars  : starListType;
        variable number : natural := 0;
        procedure clear is
        begin
            number := 0;
        end procedure;
        procedure add(star : starType) is
        begin
            number := number + 1;
            stars(number) := star;
        end procedure;
        procedure dropFirst(amount : natural) is
        begin
            for i in amount+1 to number loop
                stars(i-amount) := stars(i);
            end loop;
            number := number - amount;
        end procedure;
        impure function count return natural is
        begin
            return number;
        end function;
        impure function get(index : positive) return starType is
        begin
            return stars(index);
        end function;
    end protected body boardType;

    -- Number of stars of the image that ended before the last one.
    signal lastStars, previousStars : natural := 0;

    shared variable board  : boardType;
    shared variable random : randomType;
    shared variable jitter : randomType;
begin

    clk <= not clk after 5 ns when not finished else '0';

    dut : entity work.starTrackerTop
        generic map (IMAGE_WIDTH => W, IMAGE_HEIGHT => H,
                     FOCAL_Q10 => FOCAL_Q10, FIFO_DEPTH => FIFO_DEPTH)
        port map (
            clk => clk, rst => rst,
            background => to_unsigned(BACKGROUND, PIXEL_BITS),
            threshold  => to_unsigned(THRESHOLD, PIXEL_BITS),
            minPixels  => to_unsigned(MIN_PIXELS, 5),
            pixelValid => pixelValid, pixelSof => pixelSof, pixelData => pixelData,
            starValid => starValid, starReady => starReady,
            starX => starX, starY => starY, starFlux => starFlux,
            starUnitX => unitX, starUnitY => unitY, starUnitZ => unitZ,
            frameDone => frameDone, frameStars => frameStars, frameDiscarded => frameDiscarded);

    readyDriver : process (clk)
    begin
        if rising_edge(clk) then
            case readyMode is
                when ALWAYS_READY => starReady <= '1';
                when NEVER_READY  => starReady <= '0';
                when RANDOM_READY => starReady <= '1' when jitter.uniformReal < 0.02 else '0';
            end case;
        end if;
    end process readyDriver;

    monitor : process (clk)
        variable waiting : boolean := false;
        variable heldX   : coordType;
        variable heldZ   : unitType;
    begin
        if rising_edge(clk) then
            if waiting then
                assert starValid = '1' and starX = heldX and unitZ = heldZ
                    report "output changed while waiting for starReady" severity failure;
            end if;
            waiting := starValid = '1' and starReady = '0' and rst = '0';
            heldX   := starX;
            heldZ   := unitZ;
            if frameDone = '1' then
                previousStars <= lastStars;
                lastStars     <= to_integer(frameStars);
            end if;
            if starValid = '1' and starReady = '1' then
                board.add((coordToReal(starX), coordToReal(starY), real(to_integer(starFlux)),
                           to_integer(unitX), to_integer(unitY), to_integer(unitZ)));
            end if;
        end if;
    end process monitor;

    stimulus : process
        type pixelImageType is array (0 to H-1, 0 to W-1) of natural range 0 to 4095;
        variable pixels     : pixelImageType;
        variable image      : realImagePtr;
        variable worstPixel : real := 0.0;
        variable worstUnit  : real := 0.0;
        variable checked    : natural := 0;

        procedure blank is
        begin
            for r in 0 to H-1 loop
                for c in 0 to W-1 loop
                    image(r, c) := 0.0;
                end loop;
            end loop;
        end procedure;

        -- Star at a pixel position (column, row), not relative to the center.
        procedure star(col, row, flux : real) is
        begin
            addStar(image, col-real(W-1)/2.0, row-real(H-1)/2.0, flux, SIGMA);
        end procedure;

        procedure quantize(noise : real) is
        begin
            for r in 0 to H-1 loop
                for c in 0 to W-1 loop
                    pixels(r, c) := to_integer(toPixel(
                        image(r, c) + real(BACKGROUND) + noise*random.gaussian));
                end loop;
            end loop;
        end procedure;

        procedure send(pixelCount : positive; gapRate : real) is
            variable sent : natural := 0;
        begin
            while sent < pixelCount loop
                if random.uniformReal < gapRate then
                    pixelValid <= '0';
                    pixelSof   <= '0';
                    pixelData  <= (others => 'X');
                else
                    pixelValid <= '1';
                    pixelSof   <= '1' when sent = 0 else '0';
                    pixelData  <= to_unsigned(pixels(sent/W, sent mod W), PIXEL_BITS);
                    sent := sent + 1;
                end if;
                wait until rising_edge(clk);
            end loop;
            pixelValid <= '0';
            pixelSof   <= '0';
        end procedure;

        procedure waitDone is
        begin
            for i in 1 to 2_000_000 loop
                wait until rising_edge(clk);
                if frameDone = '1' then
                    return;
                end if;
            end loop;
            report "frameDone never arrives" severity failure;
        end procedure;

        -- expected < 0 means that only the reference model is used.
        procedure check(name : string; expected : integer; expectedDiscarded : natural := 0) is
            variable found, rejects, lit : natural := 0;
            variable peak : boolean;
            variable centerValue, value : integer;
            variable flux, mx, my : integer;
            variable x, y, norm : real;
            variable got : starType;
            procedure compareUnit(measured : integer; exact : real) is
                constant error : real := abs(real(measured) - exact*2.0**UNIT_FRAC);
            begin
                worstUnit := realmax(worstUnit, error);
                assert error <= 1.0
                    report name & ": wrong unit vector, error in LSB " & real'image(error) severity failure;
            end procedure;
        begin
            for r in 2 to H-3 loop
                for c in 2 to W-3 loop
                    centerValue := pixels(r, c);
                    next when centerValue - BACKGROUND <= THRESHOLD;
                    peak := true;
                    lit := 0; flux := 0; mx := 0; my := 0;
                    for dr in -2 to 2 loop
                        for dc in -2 to 2 loop
                            value := pixels(r+dr, c+dc);
                            if (dr < 0 or (dr = 0 and dc < 0)) and value >= centerValue then
                                peak := false;
                            elsif value > centerValue then
                                peak := false;
                            end if;
                            value := value - BACKGROUND;
                            if value > THRESHOLD then
                                lit := lit + 1;
                            end if;
                            flux := flux + value;
                            mx := mx + dc*value;
                            my := my + dr*value;
                        end loop;
                    end loop;
                    next when not peak or lit < MIN_PIXELS;
                    if abs(mx) >= flux or abs(my) >= flux then
                        rejects := rejects + 1;
                        next;
                    end if;

                    found := found + 1;
                    assert found <= board.count report name & ": missing star" severity failure;
                    got := board.get(found);
                    x := real(c) - real(W-1)/2.0 + real(mx)/real(flux);
                    y := real(r) - real(H-1)/2.0 + real(my)/real(flux);
                    worstPixel := realmax(worstPixel, realmax(abs(got.x-x), abs(got.y-y)));
                    assert abs(got.x-x) <= 0.5001/2.0**COORD_FRAC and abs(got.y-y) <= 0.5001/2.0**COORD_FRAC
                        report name & ": wrong centroid" severity failure;
                    assert got.flux = real(flux) report name & ": wrong flux" severity failure;

                    -- The unit vector is checked from the centroid delivered.
                    norm := sqrt(got.x**2 + got.y**2 + (real(FOCAL_Q10)/1024.0)**2);
                    compareUnit(got.ux, got.x/norm);
                    compareUnit(got.uy, got.y/norm);
                    compareUnit(got.uz, real(FOCAL_Q10)/1024.0/norm);
                    checked := checked + 1;
                end loop;
            end loop;

            assert board.count = found
                report name & ": " & integer'image(board.count) & " stars, the reference finds "
                       & integer'image(found) severity failure;
            assert expected < 0 or found = expected
                report name & ": " & integer'image(found) & " stars, expected "
                       & integer'image(expected) severity failure;
            assert to_integer(frameStars) = found
                report name & ": wrong frameStars" severity failure;
            assert rejects = expectedDiscarded or expected < 0
                report name & ": unexpected rejected stars " & integer'image(rejects) severity failure;
            assert to_integer(frameDiscarded) = rejects
                report name & ": wrong frameDiscarded" severity failure;
            report "  ok  " & name & " (" & integer'image(found) & " stars)";
            board.clear;
        end procedure;

        procedure run(name : string; expected : integer; gapRate : real := 0.0;
                      expectedDiscarded : natural := 0) is
        begin
            send(W*H, gapRate);
            waitDone;
            check(name, expected, expectedDiscarded);
        end procedure;

        variable delivered : natural;
    begin
        random.seed(7);
        jitter.seed(11);
        image := new realImageType(0 to H-1, 0 to W-1);
        for i in 1 to 4 loop
            wait until rising_edge(clk);
        end loop;
        rst <= '0';
        wait until rising_edge(clk);

        blank;
        quantize(0.0);
        run("empty image", 0);

        -- One star must give one detection at any position inside its pixel,
        -- and at the exact boundary where two or four pixels are equal.
        for i in 0 to 4 loop
            for j in 0 to 4 loop
                blank;
                star(30.0+0.25*real(i), 20.0+0.25*real(j), 2000.0);
                quantize(0.0);
                send(W*H, 0.0);
                waitDone;
                assert board.count = 1 report "subpixel sweep: not one star" severity failure;
                assert abs(board.get(1).x + real(W-1)/2.0 - 30.0 - 0.25*real(i)) < 0.03
                   and abs(board.get(1).y + real(H-1)/2.0 - 20.0 - 0.25*real(j)) < 0.03
                    report "subpixel sweep: centroid far from the true position" severity failure;
                check("subpixel sweep", 1);
            end loop;
        end loop;

        -- Centers in the corners of the useful area, and one pixel outside it.
        blank;
        star(2.0, 2.0, 2000.0);
        star(real(W-3), 2.0, 2000.0);
        star(2.0, real(H-3), 2000.0);
        star(real(W-3), real(H-3), 2000.0);
        quantize(0.0);
        run("corners", 4);
        blank;
        star(1.0, 30.0, 2000.0);
        star(real(W-2), 30.0, 2000.0);
        star(40.0, 1.0, 2000.0);
        star(40.0, real(H-2), 2000.0);
        quantize(0.0);
        run("border", 0);

        -- Stars separated just enough to be two local maxima.
        blank;
        star(20.0, 20.0, 2000.0);
        star(24.0, 20.0, 2000.0);
        star(50.0, 20.0, 2000.0);
        star(50.0, 24.0, 2000.0);
        quantize(0.0);
        run("close pairs", 4);

        -- Hot pixels, alone and in a pair, do not reach MIN_PIXELS.
        blank;
        image(10, 10) := 3000.0;
        image(40, 60) := 4000.0;
        image(30, 30) := 500.0;
        image(30, 31) := 500.0;
        star(50.0, 50.0, 1000.0);
        quantize(0.0);
        run("hot pixels", 1);

        -- Three pixels in a line that are almost equal: no clean centroid.
        blank;
        image(30, 40) := 1000.0;
        image(30, 42) := 990.0;
        image(29, 42) := 990.0;
        image(31, 42) := 990.0;
        quantize(0.0);
        run("not a star image", 0, expectedDiscarded => 1);

        -- Fully saturated image: the largest possible values must not overflow.
        for r in 0 to H-1 loop
            for c in 0 to W-1 loop
                pixels(r, c) := 4095;
            end loop;
        end loop;
        run("saturated image", 0);

        -- Random star fields with noise, gaps in the input and slow output.
        for i in 1 to 30 loop
            blank;
            for k in 1 to 6 loop
                star(2.0 + random.uniformReal*real(W-5), 2.0 + random.uniformReal*real(H-5),
                     200.0*10.0**(2.0*random.uniformReal));
            end loop;
            quantize(4.0);
            if i > 20 then
                readyMode <= RANDOM_READY;
            end if;
            run("random field", -1, gapRate => 0.3*real(i mod 3));
        end loop;
        readyMode <= ALWAYS_READY;

        -- Two images without any pause between them.
        blank;
        star(20.0, 60.0, 2000.0);
        star(70.0, 61.0, 2000.0);
        quantize(0.0);
        send(W*H, 0.0);
        send(W*H, 0.0);
        waitDone;
        wait until rising_edge(clk);
        assert previousStars = 2 and board.count = 4
            report "back to back: wrong first image" severity failure;
        board.dropFirst(2);
        check("back to back images", 2);

        -- An interrupted image is closed and does not change the next one.
        send(W*(H-2) + 30, 0.0);
        send(W*H, 0.0);
        waitDone;
        wait until rising_edge(clk);
        assert previousStars = 1 and board.count = 3
            report "interrupted image: wrong number of stars" severity failure;
        board.dropFirst(1);
        check("image after an interrupted one", 2);

        -- Output blocked: the queue fills up and every lost star is counted.
        readyMode <= NEVER_READY;
        blank;
        for i in 0 to 5 loop
            for j in 0 to 4 loop
                star(8.0+12.0*real(i), 8.0+11.0*real(j), 2000.0);
            end loop;
        end loop;
        quantize(0.0);
        send(W*H, 0.0);
        for i in 1 to 100 loop
            wait until rising_edge(clk);
        end loop;
        readyMode <= ALWAYS_READY;
        waitDone;
        delivered := board.count;
        assert delivered >= FIFO_DEPTH-2 and to_integer(frameStars) = delivered
               and delivered + to_integer(frameDiscarded) = 30
            report "full queue: the stars do not add up" severity failure;
        report "  ok  full queue (" & integer'image(delivered) & " delivered, "
               & integer'image(to_integer(frameDiscarded)) & " discarded)";
        board.clear;

        report "PASS tbStarTracker: " & integer'image(checked) & " stars checked, largest error "
               & to_string(worstPixel, "%.5f") & " px and " & to_string(worstUnit, "%.2f") & " LSB of unit vector";
        finished <= true;
        wait;
    end process stimulus;

end architecture sim;
