--============================================================================
-- starFifo - Queue between the detector, which cannot wait, and the slower
--            arithmetic.
--
-- A star that finds the queue full is lost and counted as discarded, together
-- with the ones rejected by the detector. The end-of-image entry carries that
-- count and then clears it. The last places of the queue are kept for these
-- entries, so that an image is always closed.
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use work.starTrackerPkg.all;

entity starFifo is
    generic (
        DEPTH : positive range 4 to 4096 := 64
    );
    port (
        clk       : in  std_logic;
        rst       : in  std_logic;
        starValid : in  std_logic;
        rejected  : in  std_logic;
        star      : in  detectionType;
        frameEnd  : in  std_logic;
        outValid  : out std_logic;
        outReady  : in  std_logic;
        outData   : out detectionType
    );
end entity starFifo;

architecture rtl of starFifo is
    constant RESERVED : positive := 2;

    type memoryType is array (0 to DEPTH-1) of detectionType;
    signal memory     : memoryType := (others => DETECTION_NONE);
    signal writeIndex : natural range 0 to DEPTH-1 := 0;
    signal readIndex  : natural range 0 to DEPTH-1 := 0;
    signal used       : natural range 0 to DEPTH   := 0;
    signal discarded  : countType := (others => '0');

    function following(index : natural) return natural is
    begin
        if index = DEPTH-1 then
            return 0;
        end if;
        return index + 1;
    end function;
begin

    outValid <= '1' when used > 0 else '0';
    outData  <= memory(readIndex);

    process (clk)
        variable push  : boolean;
        variable pop   : boolean;
        variable entry : detectionType;
    begin
        if rising_edge(clk) then
            pop   := used > 0 and outReady = '1';
            push  := false;
            entry := star;

            if frameEnd = '1' then
                entry            := DETECTION_NONE;
                entry.endOfFrame := '1';
                entry.discarded  := discarded;
                discarded        <= (others => '0');
                push             := used < DEPTH;
            elsif starValid = '1' and used < DEPTH-RESERVED then
                push := true;
            elsif (starValid = '1' or rejected = '1') and discarded /= (COUNT_BITS-1 downto 0 => '1') then
                discarded <= discarded + 1;
            end if;

            if push then
                memory(writeIndex) <= entry;
                writeIndex         <= following(writeIndex);
            end if;
            if pop then
                readIndex <= following(readIndex);
            end if;
            if push and not pop then
                used <= used + 1;
            elsif pop and not push then
                used <= used - 1;
            end if;

            if rst = '1' then
                writeIndex <= 0;
                readIndex  <= 0;
                used       <= 0;
                discarded  <= (others => '0');
            end if;
        end if;
    end process;

end architecture rtl;
