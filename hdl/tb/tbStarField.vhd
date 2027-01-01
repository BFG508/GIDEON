--============================================================================
-- tbStarField - Full 2048x2048 image of a real star field.
--
-- The stars come from exportSTRTestVectors.m. The testbench draws them with
-- the noise of a representative CMOS detector, and compares the centroids
-- measured by the design with the error that GIDEON assumes (sigmaCentroid).
--
-- Assumptions, which are not defined in GIDEON:
--   Light        250000 electrons in 50 ms for a star of magnitude 0
--   Star image   Gaussian with a sigma of 0.7 px
--   Detector     3.3 electrons per DN, read noise of 13 electrons, 12 bits
--   Background   100 DN, uniform
--
-- The accuracy is judged with the stars inside the magnitude limit that are
-- isolated and not saturated. The rest are counted apart. The identified stars
-- must have the right HIP number.
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use ieee.math_real.all;
use std.textio.all;
use work.starTrackerPkg.all;
use work.starTestPkg.all;

entity tbStarField is
    generic (
        SEED       : positive := 1;
        SCENE_FILE : string := "tb/vectors/starField.txt";
        RESULT_FILE : string := ""  -- measured stars, for mainSTRHDL.m
    );
end entity tbStarField;

architecture sim of tbStarField is
    constant W          : positive := 2048;
    constant H          : positive := 2048;
    constant FOCAL_Q10  : positive := 5946770;
    constant BACKGROUND : natural := 100;
    constant THRESHOLD  : natural := 20;   -- about 5 sigma of read noise
    constant MIN_PIXELS : natural := 2;

    constant ZERO_MAG_ELECTRONS : real := 250000.0;
    constant ELECTRONS_PER_DN   : real := 3.3;
    constant READ_NOISE         : real := 13.0;
    constant PSF_SIGMA          : real := 0.7;

    constant MATCH_RADIUS     : real := 1.5;   -- [px]
    constant ISOLATION_RADIUS : real := 7.0;   -- [px]
    constant MAX_STARS        : positive := 2000;
    constant ARCSEC           : real := 3600.0*180.0/MATH_PI;

    type starType is record
        magnitude, x, y, sigma, ux, uy, uz : real;
        flux, hip : integer;
    end record;
    type starListType is array (1 to MAX_STARS) of starType;

    type boardType is protected
        procedure add(star : starType);
        impure function count return natural;
        impure function get(index : positive) return starType;
    end protected boardType;

    type boardType is protected body
        variable stars  : starListType;
        variable number : natural := 0;
        procedure add(star : starType) is
        begin
            assert number < MAX_STARS report "too many detections" severity failure;
            number := number + 1;
            stars(number) := star;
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

    shared variable board      : boardType;
    shared variable identified : boardType;
    shared variable rejections : boardType;  -- removed by the shape check

    signal clk        : std_logic := '0';
    signal rst        : std_logic := '1';
    signal finished   : boolean := false;
    signal pixelValid : std_logic := '0';
    signal pixelSof   : std_logic := '0';
    signal pixelData  : pixelType := (others => '0');
    signal starValid  : std_logic;
    signal starX, starY : coordType;
    signal starFlux   : sumType;
    signal unitX, unitY, unitZ : unitType;
    signal frameDone  : std_logic;
    signal frameStars, frameDiscarded : countType;
    signal identValid, identDone, identSolved : std_logic;
    signal identHip   : hipType;
    signal identX, identY, identZ : unitType;
    signal identCount : unsigned(5 downto 0);
begin

    clk <= not clk after 5 ns when not finished else '0';

    dut : entity work.starTrackerIdTop
        generic map (IMAGE_WIDTH => W, IMAGE_HEIGHT => H, FOCAL_Q10 => FOCAL_Q10)
        port map (
            clk => clk, rst => rst,
            background => to_unsigned(BACKGROUND, PIXEL_BITS),
            threshold  => to_unsigned(THRESHOLD, PIXEL_BITS),
            minPixels  => to_unsigned(MIN_PIXELS, 5),
            pixelValid => pixelValid, pixelSof => pixelSof, pixelData => pixelData,
            starValid => starValid, starReady => '1',
            starX => starX, starY => starY, starFlux => starFlux,
            starUnitX => unitX, starUnitY => unitY, starUnitZ => unitZ,
            frameDone => frameDone, frameStars => frameStars, frameDiscarded => frameDiscarded,
            identValid => identValid, identReady => '1', identHip => identHip,
            identUnitX => identX, identUnitY => identY, identUnitZ => identZ,
            identDone => identDone, identSolved => identSolved, identCount => identCount,
            identSkipped => open);

    monitor : process (clk)
    begin
        if rising_edge(clk) and starValid = '1' then
            board.add((0.0, coordToReal(starX), coordToReal(starY), 0.0,
                       unitToReal(unitX), unitToReal(unitY), unitToReal(unitZ),
                       to_integer(starFlux), 0));
        end if;
        if rising_edge(clk) and identValid = '1' then
            identified.add((0.0, 0.0, 0.0, 0.0,
                            unitToReal(identX), unitToReal(identY), unitToReal(identZ),
                            0, to_integer(identHip)));
        end if;
    end process monitor;

    -- The detector discards what does not look like a star. Any other discarded
    -- star would be one lost because the queue was full.
    -- (GHDL 4.1 needs absolute names here.)
    rejectionMonitor : process
        alias rejected  is << signal .tbStarField.dut.measurement.rejected  : std_logic >>;
        alias detection is << signal .tbStarField.dut.measurement.detection : detectionType >>;
    begin
        wait until rising_edge(clk);
        if rejected = '1' then
            rejections.add((0.0, real(to_integer(detection.col)) - real(W-1)/2.0,
                            real(to_integer(detection.row)) - real(H-1)/2.0, 0.0, 0.0, 0.0, 0.0, 0, 0));
        end if;
    end process rejectionMonitor;

    stimulus : process
        file scene           : text open read_mode is SCENE_FILE;
        variable row         : line;
        variable random      : randomType;
        variable image       : realImagePtr;
        variable sky         : starListType;
        variable number      : natural;
        variable width, height : natural;
        variable focal       : real;
        variable electrons   : real;
        variable measured    : starType;

        type flagListType is array (1 to MAX_STARS) of boolean;
        variable matched     : flagListType := (others => false);
        variable isolated    : boolean;
        variable best        : natural;
        variable distance, bestDistance : real;
        variable peakPixel   : real;

        variable required, requiredFound, border, saturated, crowded : natural := 0;
        variable used, faint, unexplained : natural := 0;
        variable errorX, errorY, ratio, cross : real;
        variable sumSquares, sumRatio, sumAngle, worstRatio : real := 0.0;

        -- Results by magnitude: up to 4, 4 to 5, 5 to 6, and 6 to the limit.
        type realBinType is array (0 to 3) of real;
        type countBinType is array (0 to 3) of natural;
        variable binSquares, binModel : realBinType := (others => 0.0);
        variable binCount : countBinType := (others => 0);
        variable bin : natural range 0 to 3;

        procedure writeResult is
            file output : text;
            procedure writeStar(kind : string; star : starType) is
            begin
                write(row, kind & " " & integer'image(star.hip) & " " & integer'image(star.flux)
                           & " " & to_string(star.ux, "%.10f") & " " & to_string(star.uy, "%.10f")
                           & " " & to_string(star.uz, "%.10f"));
                writeline(output, row);
            end procedure;
        begin
            file_open(output, RESULT_FILE, write_mode);
            write(row, string'("# Written by tbStarField.vhd, seed ") & integer'image(SEED));
            writeline(output, row);
            write(row, string'("# 1 = measured star, 2 = identified star. Then HIP, flux [DN], unit vector in the sensor frame"));
            writeline(output, row);
            for k in 1 to board.count loop
                writeStar("1", board.get(k));
            end loop;
            for k in 1 to identified.count loop
                writeStar("2", identified.get(k));
            end loop;
            file_close(output);
        end procedure;

        procedure nextRow is
        begin
            loop
                assert not endfile(scene) report "scene file too short" severity failure;
                readline(scene, row);
                exit when row'length > 0 and row(row'low) /= '#';
            end loop;
        end procedure;
    begin
        random.seed(SEED);
        nextRow;
        read(row, number); read(row, width); read(row, height); read(row, focal);
        assert width = W and height = H and abs(focal*1024.0 - real(FOCAL_Q10)) < 1.0
            report "the scene and the design have different optics" severity failure;
        assert number <= MAX_STARS report "too many stars in the scene" severity failure;

        image := new realImageType(0 to H-1, 0 to W-1);
        for r in 0 to H-1 loop
            for c in 0 to W-1 loop
                image(r, c) := 0.0;
            end loop;
        end loop;
        for i in 1 to number loop
            nextRow;
            read(row, sky(i).hip); read(row, sky(i).magnitude); read(row, sky(i).x);  read(row, sky(i).y);
            read(row, sky(i).sigma);     read(row, sky(i).ux); read(row, sky(i).uy);
            read(row, sky(i).uz);
            addStar(image, sky(i).x, sky(i).y,
                    ZERO_MAG_ELECTRONS*10.0**(-0.4*sky(i).magnitude), PSF_SIGMA);
        end loop;

        wait until rising_edge(clk);
        wait until rising_edge(clk);
        rst <= '0';
        for r in 0 to H-1 loop
            for c in 0 to W-1 loop
                electrons  := image(r, c);
                if electrons > 0.0 then
                    electrons := electrons + sqrt(electrons)*random.gaussian;
                end if;
                electrons  := electrons + READ_NOISE*random.gaussian;
                pixelValid <= '1';
                pixelSof   <= '1' when r = 0 and c = 0 else '0';
                pixelData  <= toPixel(electrons/ELECTRONS_PER_DN + real(BACKGROUND));
                wait until rising_edge(clk);
            end loop;
        end loop;
        pixelValid <= '0';
        for i in 1 to 100000 loop
            wait until rising_edge(clk);
            exit when frameDone = '1';
        end loop;
        assert frameDone = '1' report "the image does not finish" severity failure;
        assert to_integer(frameStars) = board.count report "wrong frameStars" severity failure;

        for i in 1 to 1_000_000 loop
            exit when identDone = '1';
            wait until rising_edge(clk);
        end loop;
        assert identDone = '1' and identSolved = '1' report "the image is not identified" severity failure;
        for k in 1 to identified.count loop
            best := 0;
            for i in 1 to number loop
                if sky(i).hip = identified.get(k).hip then
                    best := i;
                end if;
            end loop;
            assert best > 0 report "identified star that is not in the scene" severity failure;
            -- 1.5 px is 2.6e-4 rad.
            assert abs(identified.get(k).ux - sky(best).ux) < 2.6e-4
               and abs(identified.get(k).uy - sky(best).uy) < 2.6e-4
                report "wrong identification" severity failure;
        end loop;
        report "Identified: " & integer'image(identified.count) & " of the 16 brightest stars, none wrong";

        for i in 1 to number loop
            best := 0;
            bestDistance := MATCH_RADIUS;
            for k in 1 to board.count loop
                distance := sqrt((board.get(k).x-sky(i).x)**2 + (board.get(k).y-sky(i).y)**2);
                if distance < bestDistance then
                    bestDistance := distance;
                    best := k;
                end if;
            end loop;
            if best > 0 then
                matched(best) := true;
            end if;

            if sky(i).sigma < 0.0 then
                if best > 0 then
                    faint := faint + 1;
                end if;
                next;
            end if;
            if abs(sky(i).x) > real(W)/2.0-3.0 or abs(sky(i).y) > real(H)/2.0-3.0 then
                border := border + 1;
                next;
            end if;
            isolated := true;
            for k in 1 to number loop
                if k /= i and sqrt((sky(k).x-sky(i).x)**2 + (sky(k).y-sky(i).y)**2) < ISOLATION_RADIUS then
                    isolated := false;
                end if;
            end loop;
            if not isolated then
                crowded := crowded + 1;
                next;
            end if;

            required := required + 1;
            if best = 0 then
                report "  missed: magnitude " & to_string(sky(i).magnitude, "%.2f");
                next;
            end if;
            requiredFound := requiredFound + 1;

            peakPixel := image(integer(round(sky(i).y+real(H-1)/2.0)), integer(round(sky(i).x+real(W-1)/2.0)));
            if peakPixel/ELECTRONS_PER_DN + real(BACKGROUND) > 4000.0 then
                saturated := saturated + 1;
                next;
            end if;

            measured := board.get(best);
            errorX := measured.x - sky(i).x;
            errorY := measured.y - sky(i).y;
            ratio  := realmax(abs(errorX), abs(errorY))/sky(i).sigma;
            used       := used + 1;
            sumSquares := sumSquares + errorX**2 + errorY**2;
            sumRatio   := sumRatio + (errorX**2 + errorY**2)/sky(i).sigma**2;
            worstRatio := realmax(worstRatio, ratio);

            -- Angle between the measured and the exact direction.
            cross := sqrt((measured.uy*sky(i).uz - measured.uz*sky(i).uy)**2
                        + (measured.uz*sky(i).ux - measured.ux*sky(i).uz)**2
                        + (measured.ux*sky(i).uy - measured.uy*sky(i).ux)**2);
            sumAngle := sumAngle + cross**2;

            bin := integer(realmin(realmax(floor(sky(i).magnitude)-3.0, 0.0), 3.0));
            binCount(bin)   := binCount(bin) + 1;
            binSquares(bin) := binSquares(bin) + errorX**2 + errorY**2;
            binModel(bin)   := binModel(bin) + 2.0*sky(i).sigma**2;
        end loop;

        for k in 1 to board.count loop
            if not matched(k) then
                unexplained := unexplained + 1;
            end if;
        end loop;

        for k in 1 to rejections.count loop
            best := 1;
            bestDistance := real(W+H);
            for i in 1 to number loop
                distance := sqrt((rejections.get(k).x-sky(i).x)**2 + (rejections.get(k).y-sky(i).y)**2);
                if distance < bestDistance then
                    bestDistance := distance;
                    best := i;
                end if;
            end loop;
            report "  rejected by its shape: " & to_string(bestDistance, "%.1f")
                   & " px from a star of magnitude " & to_string(sky(best).magnitude, "%.2f");
        end loop;

        report "Detections: " & integer'image(board.count) & ", discarded: "
               & integer'image(to_integer(frameDiscarded));
        report "Stars within the limit, isolated and off the border: " & integer'image(requiredFound)
               & " found of " & integer'image(required);
        report "Not judged: " & integer'image(crowded) & " crowded, " & integer'image(border)
               & " on the border, " & integer'image(saturated) & " saturated";
        report "Fainter stars also found: " & integer'image(faint)
               & ", detections without a star: " & integer'image(unexplained);
        for b in 0 to 3 loop
            if binCount(b) > 0 then
                report "  magnitude bin " & integer'image(b) & ": " & integer'image(binCount(b))
                       & " stars, error " & to_string(sqrt(binSquares(b)/real(2*binCount(b))), "%.4f")
                       & " px, GIDEON assumes " & to_string(sqrt(binModel(b)/real(2*binCount(b))), "%.4f") & " px";
            end if;
        end loop;
        assert used > 0 report "no star can be judged" severity failure;
        report "Error per axis: " & to_string(sqrt(sumSquares/real(2*used)), "%.4f")
               & " px RMS. Direction error: " & to_string(ARCSEC*sqrt(sumAngle/real(used)), "%.2f") & " arcsec RMS";
        report "Error relative to sigmaCentroid: " & to_string(sqrt(sumRatio/real(2*used)), "%.3f")
               & " RMS, " & to_string(worstRatio, "%.2f") & " worst";

        assert real(requiredFound) >= 0.95*real(required)
            report "less than 95 % of the stars found" severity failure;
        assert unexplained = 0 report "false detections" severity failure;
        assert to_integer(frameDiscarded) = rejections.count
            report "stars lost because the queue was full" severity failure;
        assert sumRatio/real(2*used) <= 1.0
            report "the error is larger than GIDEON assumes" severity failure;
        if RESULT_FILE /= "" then
            writeResult;
        end if;
        report "PASS tbStarField, seed " & integer'image(SEED);
        finished <= true;
        wait;
    end process stimulus;

end architecture sim;
