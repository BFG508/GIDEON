--============================================================================
-- starTrackerIdTop - From the pixels of an image to identified stars.
--
-- starTrackerTop measures every star and starIdentifier recognizes the
-- brightest ones. The stream of measured stars is also an output. See both
-- files for the meaning of the ports.
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use work.starTrackerPkg.all;

entity starTrackerIdTop is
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
        frameDiscarded : out countType;

        identValid     : out std_logic;
        identReady     : in  std_logic;
        identHip       : out hipType;
        identUnitX     : out unitType;
        identUnitY     : out unitType;
        identUnitZ     : out unitType;
        identDone      : out std_logic;
        identSolved    : out std_logic;
        identCount     : out unsigned(5 downto 0);
        identSkipped   : out std_logic
    );
end entity starTrackerIdTop;

architecture rtl of starTrackerIdTop is
    signal accepted : std_logic;
begin

    measurement : entity work.starTrackerTop
        generic map (IMAGE_WIDTH => IMAGE_WIDTH, IMAGE_HEIGHT => IMAGE_HEIGHT,
                     FOCAL_Q10 => FOCAL_Q10, FIFO_DEPTH => FIFO_DEPTH)
        port map (
            clk => clk, rst => rst,
            background => background, threshold => threshold, minPixels => minPixels,
            pixelValid => pixelValid, pixelSof => pixelSof, pixelData => pixelData,
            starValid => starValid, starReady => starReady,
            starX => starX, starY => starY, starFlux => starFlux,
            starUnitX => starUnitX, starUnitY => starUnitY, starUnitZ => starUnitZ,
            frameDone => frameDone, frameStars => frameStars, frameDiscarded => frameDiscarded);

    accepted <= starValid and starReady;

    identification : entity work.starIdentifier
        port map (
            clk => clk, rst => rst,
            starValid => accepted, starFlux => starFlux,
            starUnitX => starUnitX, starUnitY => starUnitY, starUnitZ => starUnitZ,
            frameDone => frameDone, skipped => identSkipped,
            identValid => identValid, identReady => identReady, identHip => identHip,
            identUnitX => identUnitX, identUnitY => identUnitY, identUnitZ => identUnitZ,
            identDone => identDone, identSolved => identSolved, identCount => identCount);

end architecture rtl;
