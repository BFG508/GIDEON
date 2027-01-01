--============================================================================
-- seqDivider - Unsigned restoring divider, one quotient bit per clock.
--
-- start is accepted when busy = '0'. done is high for one clock, NUM_BITS
-- clocks later, and the results hold until the next start. A zero denominator
-- returns a quotient with all its bits set.
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;

entity seqDivider is
    generic (
        NUM_BITS : positive := 28;
        DEN_BITS : positive := 18
    );
    port (
        clk         : in  std_logic;
        rst         : in  std_logic;
        start       : in  std_logic;
        numerator   : in  unsigned(NUM_BITS-1 downto 0);
        denominator : in  unsigned(DEN_BITS-1 downto 0);
        busy        : out std_logic;
        done        : out std_logic;
        quotient    : out unsigned(NUM_BITS-1 downto 0);
        remainder   : out unsigned(DEN_BITS-1 downto 0)
    );
end entity seqDivider;

architecture rtl of seqDivider is
    signal running  : std_logic := '0';
    signal bitsLeft : natural range 0 to NUM_BITS := 0;
    signal shiftReg : unsigned(NUM_BITS-1 downto 0) := (others => '0');
    signal partial  : unsigned(DEN_BITS-1 downto 0) := (others => '0');
    signal divisor  : unsigned(DEN_BITS-1 downto 0) := (others => '0');
begin

    busy      <= running;
    quotient  <= shiftReg;
    remainder <= partial;

    process (clk)
        variable trial : unsigned(DEN_BITS downto 0);
    begin
        if rising_edge(clk) then
            done <= '0';
            if rst = '1' then
                running <= '0';
            elsif running = '0' then
                if start = '1' then
                    running  <= '1';
                    bitsLeft <= NUM_BITS;
                    shiftReg <= numerator;
                    divisor  <= denominator;
                    partial  <= (others => '0');
                end if;
            else
                -- The numerator leaves from the top as the quotient enters below.
                trial := partial & shiftReg(NUM_BITS-1);
                if trial >= divisor then
                    trial    := trial - divisor;
                    shiftReg <= shiftReg(NUM_BITS-2 downto 0) & '1';
                else
                    shiftReg <= shiftReg(NUM_BITS-2 downto 0) & '0';
                end if;
                partial  <= trial(DEN_BITS-1 downto 0);
                bitsLeft <= bitsLeft - 1;
                if bitsLeft = 1 then
                    running <= '0';
                    done    <= '1';
                end if;
            end if;
        end if;
    end process;

end architecture rtl;
