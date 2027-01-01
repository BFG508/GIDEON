--============================================================================
-- tbStarIdentifier - Identification at random attitudes, without images.
--
-- The scenes come from exportSTRIdentificationScenes.m, with the noise of the
-- GIDEON star tracker model and a false star in every second one. No star may
-- receive a wrong HIP number, and 95 % of the scenes must be solved.
--
-- It also covers images with few or no stars, an output that has to wait, and
-- an image that ends while the previous one is being identified.
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use std.textio.all;
use work.starTrackerPkg.all;

entity tbStarIdentifier is
    generic (
        SCENE_FILE : string := "tb/vectors/identificationScenes.txt"
    );
end entity tbStarIdentifier;

architecture sim of tbStarIdentifier is
    constant MAX_SCENE : positive := 300;

    signal clk       : std_logic := '0';
    signal rst       : std_logic := '1';
    signal finished  : boolean := false;
    signal starValid : std_logic := '0';
    signal starFlux  : sumType := (others => '0');
    signal starX, starY, starZ : unitType := (others => '0');
    signal frameDone, skipped : std_logic := '0';
    signal identValid, identDone, identSolved : std_logic;
    signal identReady : std_logic := '1';
    signal identHip   : hipType;
    signal identX, identY, identZ : unitType;
    signal identCount : unsigned(5 downto 0);
begin

    clk <= not clk after 5 ns when not finished else '0';

    dut : entity work.starIdentifier
        port map (
            clk => clk, rst => rst,
            starValid => starValid, starFlux => starFlux,
            starUnitX => starX, starUnitY => starY, starUnitZ => starZ,
            frameDone => frameDone, skipped => skipped,
            identValid => identValid, identReady => identReady, identHip => identHip,
            identUnitX => identX, identUnitY => identY, identUnitZ => identZ,
            identDone => identDone, identSolved => identSolved, identCount => identCount);

    stimulus : process
        type sceneStarType is record
            hip, flux, x, y, z : integer;
        end record;
        type sceneType is array (1 to MAX_SCENE) of sceneStarType;

        file source       : text open read_mode is SCENE_FILE;
        variable row      : line;
        variable scene    : sceneType;
        variable scenes, number : natural;
        variable clocks, worstClocks : natural := 0;
        variable solved, identified, fewest : natural := 0;
        variable delivered : natural;

        procedure nextRow is
        begin
            loop
                assert not endfile(source) report "scene file too short" severity failure;
                readline(source, row);
                exit when row'length > 0 and row(row'low) /= '#';
            end loop;
        end procedure;

        procedure readUnit(value : out integer) is
            variable coordinate : real;
        begin
            read(row, coordinate);
            value := integer(coordinate*2.0**UNIT_FRAC);
        end procedure;

        procedure send(amount : natural) is
        begin
            for i in 1 to amount loop
                starValid <= '1';
                starFlux  <= to_signed(scene(i).flux, SUM_BITS);
                starX     <= to_signed(scene(i).x, UNIT_BITS);
                starY     <= to_signed(scene(i).y, UNIT_BITS);
                starZ     <= to_signed(scene(i).z, UNIT_BITS);
                wait until rising_edge(clk);
            end loop;
            starValid <= '0';
            frameDone <= '1';
            wait until rising_edge(clk);
            frameDone <= '0';
        end procedure;

        -- Wait for the result and check the HIP number of every star.
        procedure collect(slowOutput : boolean) is
            variable position : natural;
            variable heldHip  : hipType;
        begin
            delivered := 0;
            clocks := 0;
            identReady <= '0' when slowOutput else '1';
            loop
                wait until rising_edge(clk);
                clocks := clocks + 1;
                assert clocks < 1_000_000 report "identDone never arrives" severity failure;
                exit when identDone = '1';
                next when identValid /= '1';
                if identReady = '0' then
                    heldHip := identHip;
                    for i in 1 to 3 loop
                        wait until rising_edge(clk);
                        assert identValid = '1' and identHip = heldHip
                            report "output changed while waiting" severity failure;
                    end loop;
                    identReady <= '1';
                    wait until rising_edge(clk);
                    identReady <= '0';
                end if;
                position := 0;
                for i in 1 to number loop
                    if scene(i).x = to_integer(identX) and scene(i).y = to_integer(identY)
                       and scene(i).z = to_integer(identZ) then
                        position := i;
                    end if;
                end loop;
                assert position > 0 report "identified star that was not sent" severity failure;
                assert scene(position).hip = to_integer(identHip)
                    report "wrong star: HIP " & integer'image(scene(position).hip) & " identified as "
                           & integer'image(to_integer(identHip)) severity failure;
                delivered := delivered + 1;
            end loop;
            identReady <= '1';
            assert to_integer(identCount) = delivered report "wrong identCount" severity failure;
            assert (identSolved = '1') = (delivered >= 5) report "wrong identSolved" severity failure;
        end procedure;
    begin
        wait until rising_edge(clk);
        wait until rising_edge(clk);
        rst <= '0';
        wait until rising_edge(clk);

        nextRow;
        read(row, scenes);
        fewest := MAX_SCENE;
        for s in 1 to scenes loop
            nextRow;
            read(row, number);
            assert number <= MAX_SCENE report "scene too large" severity failure;
            for i in 1 to number loop
                nextRow;
                read(row, scene(i).hip);
                read(row, scene(i).flux);
                readUnit(scene(i).x);
                readUnit(scene(i).y);
                readUnit(scene(i).z);
            end loop;
            send(number);
            collect(slowOutput => s mod 4 = 0);
            identified := identified + delivered;
            fewest := minimum(fewest, delivered);
            worstClocks := maximum(worstClocks, clocks);
            if identSolved = '1' then
                solved := solved + 1;
            else
                report "  scene " & integer'image(s) & " not solved";
            end if;
        end loop;
        assert real(solved) >= 0.95*real(scenes)
            report "less than 95 % of the scenes solved" severity failure;

        -- No stars, and fewer stars than the minimum.
        send(0);
        assert identDone = '0' severity failure;
        collect(false);
        assert delivered = 0 report "stars in an empty image" severity failure;
        send(4);
        collect(false);
        assert delivered = 0 report "four stars are not enough" severity failure;

        -- An image that ends too soon is skipped and the first one still works.
        send(number);
        send(number);
        wait until rising_edge(clk);
        assert skipped = '1' report "the second image must be skipped" severity failure;
        collect(false);
        assert identSolved = '1' report "image lost after a skipped one" severity failure;
        send(number);
        collect(false);
        assert identSolved = '1' report "no recovery after a skipped image" severity failure;

        report "PASS tbStarIdentifier: " & integer'image(solved) & " of " & integer'image(scenes)
               & " scenes solved, " & integer'image(identified) & " stars identified, none wrong. Fewest in a scene: "
               & integer'image(fewest) & ". Slowest: " & integer'image(worstClocks) & " clocks";
        finished <= true;
        wait;
    end process stimulus;

end architecture sim;
