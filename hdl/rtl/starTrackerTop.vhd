--============================================================================
-- starTrackerTop - From the pixels of an image to star unit vectors.
--
-- Input:
--   One pixel per clock at most, in raster order, while pixelValid = '1'.
--   pixelSof marks the first pixel. The pixels cannot be stopped.
--   background, threshold and minPixels must be stable during the image.
--
-- Output:
--   Stars in raster order with a valid/ready handshake. After the last one,
--   frameDone is high for one clock with the number of stars delivered and
--   discarded in that image. See starTrackerPkg for formats and axes.
--
-- FOCAL_Q10 is the focal length in pixels times 1024. The default is the one
-- of initializeSTR.m: 31.941 mm with pixels of 5.5 um.
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use work.starTrackerPkg.all;

entity starTrackerTop is
    generic (
        IMAGE_WIDTH  : positive := 2048;
        IMAGE_HEIGHT : positive := 2048;
        FOCAL_Q10    : positive := 5946770;
        FIFO_DEPTH   : positive := 64
    );
    port (
        clk            : in  std_logic;
        rst            : in  std_logic;

        background     : in  pixelType;
        threshold      : in  pixelType;
        minPixels      : in  unsigned(4 downto 0);

        pixelValid     : in  std_logic;
        pixelSof       : in  std_logic;
        pixelData      : in  pixelType;

        starValid      : out std_logic;
        starReady      : in  std_logic;
        starX          : out coordType;
        starY          : out coordType;
        starFlux       : out sumType;
        starUnitX      : out unitType;
        starUnitY      : out unitType;
        starUnitZ      : out unitType;

        frameDone      : out std_logic;
        frameStars     : out countType;
        frameDiscarded : out countType
    );
end entity starTrackerTop;

architecture rtl of starTrackerTop is
    signal windowValid    : std_logic;
    signal window         : windowType;
    signal centerCol      : indexType;
    signal centerRow      : indexType;
    signal windowFrameEnd : std_logic;

    signal detected         : std_logic;
    signal rejected         : std_logic;
    signal detection        : detectionType;
    signal detectorFrameEnd : std_logic;

    signal queueValid : std_logic;
    signal queueReady : std_logic;
    signal queueData  : detectionType;

    signal centroidValid : std_logic;
    signal centroidReady : std_logic;
    signal centroidData  : centroidType;

    signal resultValid : std_logic;
    signal resultReady : std_logic;
    signal resultData  : centroidType;

    signal starCount : countType := (others => '0');
begin

    windowStage : entity work.pixelWindow
        generic map (IMAGE_WIDTH => IMAGE_WIDTH, IMAGE_HEIGHT => IMAGE_HEIGHT)
        port map (
            clk => clk, rst => rst,
            pixelValid => pixelValid, pixelSof => pixelSof, pixelData => pixelData,
            windowValid => windowValid, window => window,
            centerCol => centerCol, centerRow => centerRow, frameEnd => windowFrameEnd);

    detectorStage : entity work.starDetector
        port map (
            clk => clk, rst => rst,
            background => background, threshold => threshold, minPixels => minPixels,
            windowValid => windowValid, window => window,
            centerCol => centerCol, centerRow => centerRow, frameEndIn => windowFrameEnd,
            starValid => detected, rejected => rejected, star => detection,
            frameEndOut => detectorFrameEnd);

    queueStage : entity work.starFifo
        generic map (DEPTH => FIFO_DEPTH)
        port map (
            clk => clk, rst => rst,
            starValid => detected, rejected => rejected, star => detection,
            frameEnd => detectorFrameEnd,
            outValid => queueValid, outReady => queueReady, outData => queueData);

    centroidStage : entity work.starCentroider
        generic map (IMAGE_WIDTH => IMAGE_WIDTH, IMAGE_HEIGHT => IMAGE_HEIGHT)
        port map (
            clk => clk, rst => rst,
            inValid => queueValid, inReady => queueReady, inData => queueData,
            outValid => centroidValid, outReady => centroidReady, outData => centroidData);

    vectorStage : entity work.unitVector
        generic map (FOCAL_Q10 => FOCAL_Q10)
        port map (
            clk => clk, rst => rst,
            inValid => centroidValid, inReady => centroidReady, inData => centroidData,
            outValid => resultValid, outReady => resultReady, outData => resultData,
            unitX => starUnitX, unitY => starUnitY, unitZ => starUnitZ);

    -- End-of-image entries are consumed here and never shown as stars.
    starValid   <= resultValid and not resultData.endOfFrame;
    resultReady <= starReady or resultData.endOfFrame;
    starX       <= resultData.x;
    starY       <= resultData.y;
    starFlux    <= resultData.flux;

    frameCounter : process (clk)
    begin
        if rising_edge(clk) then
            frameDone <= '0';
            if rst = '1' then
                starCount <= (others => '0');
            elsif resultValid = '1' and resultReady = '1' then
                if resultData.endOfFrame = '1' then
                    frameDone      <= '1';
                    frameStars     <= starCount;
                    frameDiscarded <= resultData.discarded;
                    starCount      <= (others => '0');
                else
                    starCount <= starCount + 1;
                end if;
            end if;
        end if;
    end process frameCounter;

end architecture rtl;
