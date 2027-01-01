--============================================================================
-- starTrackerPkg - Number formats and types shared by the star tracker.
--
-- Formats:
--   Pixel        unsigned, 12 bits                                       [DN]
--   Coordinate   signed, 10 fractional bits, from the detector center    [px]
--   Unit vector  signed, 22 fractional bits (1 LSB is about 0.05 arcsec)  [-]
--
-- Axes:
--   +X grows with the column and +Y with the row, as in the focal plane of
--   generateSTRMeasurements.m. The pixel in column c has its center at
--   c - (IMAGE_WIDTH-1)/2. +Z is the boresight.
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;

package starTrackerPkg is

    constant PIXEL_BITS    : positive := 12;
    constant INDEX_BITS    : positive := 11;  -- up to 2048 columns or rows
    constant COORD_FRAC    : positive := 10;
    constant COORD_BITS    : positive := 22;
    constant UNIT_FRAC     : positive := 22;
    constant UNIT_BITS     : positive := 24;
    constant COUNT_BITS    : positive := 16;

    -- Sums over the 5x5 window. The largest first moment is 30*4095 = 122850.
    constant SUM_BITS      : positive := 18;

    constant WINDOW_SIZE   : positive := 5;
    constant WINDOW_RADIUS : positive := 2;

    subtype pixelType is unsigned(PIXEL_BITS-1 downto 0);
    subtype indexType is unsigned(INDEX_BITS-1 downto 0);
    subtype coordType is signed(COORD_BITS-1 downto 0);
    subtype unitType  is signed(UNIT_BITS-1 downto 0);
    subtype sumType   is signed(SUM_BITS-1 downto 0);
    subtype countType is unsigned(COUNT_BITS-1 downto 0);
    subtype hipType   is unsigned(16 downto 0);  -- Hipparcos number

    -- window(row, column). Row 0 is the oldest row, column 0 the oldest column.
    type windowType is array (0 to WINDOW_SIZE-1, 0 to WINDOW_SIZE-1) of pixelType;

    -- Detected star, before any division. An entry with endOfFrame = '1' is not
    -- a star: it closes the image and carries its number of discarded stars.
    type detectionType is record
        endOfFrame : std_logic;
        col        : indexType;
        row        : indexType;
        flux       : sumType;
        momentX    : sumType;
        momentY    : sumType;
        discarded  : countType;
    end record;

    constant DETECTION_NONE : detectionType := (
        endOfFrame => '0',
        col        => (others => '0'),
        row        => (others => '0'),
        flux       => (others => '0'),
        momentX    => (others => '0'),
        momentY    => (others => '0'),
        discarded  => (others => '0'));

    -- Star with its subpixel centroid.
    type centroidType is record
        endOfFrame : std_logic;
        x          : coordType;
        y          : coordType;
        flux       : sumType;
        discarded  : countType;
    end record;

    constant CENTROID_NONE : centroidType := (
        endOfFrame => '0',
        x          => (others => '0'),
        y          => (others => '0'),
        flux       => (others => '0'),
        discarded  => (others => '0'));

end package starTrackerPkg;
