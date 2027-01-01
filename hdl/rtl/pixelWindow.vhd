--============================================================================
-- pixelWindow - Sliding 5x5 window over a raster pixel stream.
--
-- Four image rows are kept in one dual-port memory. pixelSof marks the first
-- pixel of an image and restarts the position, also in the middle of an
-- image. Pixels after the last one are ignored until the next pixelSof.
--
-- windowValid is high only when the window is completely inside the image, so
-- the two pixels closest to each border are never the center of a window.
-- frameEnd is high together with the last window. An image interrupted by a
-- new pixelSof is closed with frameEnd too, so its stars are not mixed with
-- those of the next one.
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use work.starTrackerPkg.all;

entity pixelWindow is
    generic (
        IMAGE_WIDTH  : positive range WINDOW_SIZE to 2**INDEX_BITS := 2048;
        IMAGE_HEIGHT : positive range WINDOW_SIZE to 2**INDEX_BITS := 2048
    );
    port (
        clk         : in  std_logic;
        rst         : in  std_logic;
        pixelValid  : in  std_logic;
        pixelSof    : in  std_logic;
        pixelData   : in  pixelType;
        windowValid : out std_logic;
        window      : out windowType;
        centerCol   : out indexType;
        centerRow   : out indexType;
        frameEnd    : out std_logic
    );
end entity pixelWindow;

architecture rtl of pixelWindow is
    constant STORED_ROWS : positive := WINDOW_SIZE-1;
    constant WORD_BITS   : positive := STORED_ROWS*PIXEL_BITS;

    -- The lowest pixel of each word is the most recent row.
    type memoryType is array (0 to IMAGE_WIDTH-1) of std_logic_vector(WORD_BITS-1 downto 0);
    signal memory     : memoryType := (others => (others => '0'));
    signal memoryWord : std_logic_vector(WORD_BITS-1 downto 0) := (others => '0');

    signal active  : std_logic := '0';
    signal nextCol : natural range 0 to IMAGE_WIDTH-1  := 0;
    signal nextRow : natural range 0 to IMAGE_HEIGHT-1 := 0;

    signal readValid : std_logic := '0';
    signal readCol   : natural range 0 to IMAGE_WIDTH-1  := 0;
    signal readRow   : natural range 0 to IMAGE_HEIGHT-1 := 0;
    signal readPixel : pixelType := (others => '0');
    signal interrupt : std_logic := '0';

    signal windowReg : windowType := (others => (others => (others => '0')));
begin

    window <= windowReg;

    -- Position of each pixel in the image.
    position : process (clk)
        variable col : natural range 0 to IMAGE_WIDTH-1;
        variable row : natural range 0 to IMAGE_HEIGHT-1;
    begin
        if rising_edge(clk) then
            readValid <= '0';
            interrupt <= '0';
            if rst = '1' then
                active <= '0';
            elsif pixelValid = '1' and (pixelSof = '1' or active = '1') then
                if pixelSof = '1' then
                    col := 0;
                    row := 0;
                else
                    col := nextCol;
                    row := nextRow;
                end if;

                readValid <= '1';
                interrupt <= pixelSof and active;
                readCol   <= col;
                readRow   <= row;
                readPixel <= pixelData;

                active <= '1';
                if col < IMAGE_WIDTH-1 then
                    nextCol <= col + 1;
                    nextRow <= row;
                else
                    nextCol <= 0;
                    if row < IMAGE_HEIGHT-1 then
                        nextRow <= row + 1;
                    else
                        active <= '0';
                    end if;
                end if;
            end if;
        end if;
    end process position;

    -- Row memory. The read and write addresses are always one pixel apart.
    rowMemory : process (clk)
        variable address : natural range 0 to IMAGE_WIDTH-1;
    begin
        if rising_edge(clk) then
            if pixelSof = '1' then
                address := 0;
            else
                address := nextCol;
            end if;
            if pixelValid = '1' then
                memoryWord <= memory(address);
            end if;
            if readValid = '1' then
                memory(readCol) <= memoryWord(WORD_BITS-PIXEL_BITS-1 downto 0)
                                   & std_logic_vector(readPixel);
            end if;
        end if;
    end process rowMemory;

    shiftWindow : process (clk)
    begin
        if rising_edge(clk) then
            windowValid <= '0';
            frameEnd    <= '0';
            if readValid = '1' then
                for r in 0 to WINDOW_SIZE-1 loop
                    for c in 0 to WINDOW_SIZE-2 loop
                        windowReg(r, c) <= windowReg(r, c+1);
                    end loop;
                end loop;
                for r in 0 to STORED_ROWS-1 loop
                    windowReg(r, WINDOW_SIZE-1) <= unsigned(
                        memoryWord((STORED_ROWS-r)*PIXEL_BITS-1 downto (STORED_ROWS-1-r)*PIXEL_BITS));
                end loop;
                windowReg(WINDOW_SIZE-1, WINDOW_SIZE-1) <= readPixel;

                if readCol >= WINDOW_SIZE-1 and readRow >= WINDOW_SIZE-1 then
                    windowValid <= not rst;
                    centerCol   <= to_unsigned(readCol-WINDOW_RADIUS, INDEX_BITS);
                    centerRow   <= to_unsigned(readRow-WINDOW_RADIUS, INDEX_BITS);
                end if;
                if interrupt = '1' or (readCol = IMAGE_WIDTH-1 and readRow = IMAGE_HEIGHT-1) then
                    frameEnd <= not rst;
                end if;
            end if;
        end if;
    end process shiftWindow;

end architecture rtl;
