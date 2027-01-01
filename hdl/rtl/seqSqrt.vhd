--============================================================================
-- seqSqrt - Integer square root rounded down, one result bit per clock.
--
-- start is accepted when busy = '0'. done is high for one clock, ROOT_BITS
-- clocks later, and the root holds until the next start.
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;

entity seqSqrt is
    generic (
        ROOT_BITS : positive := 27
    );
    port (
        clk      : in  std_logic;
        rst      : in  std_logic;
        start    : in  std_logic;
        radicand : in  unsigned(2*ROOT_BITS-1 downto 0);
        busy     : out std_logic;
        done     : out std_logic;
        root     : out unsigned(ROOT_BITS-1 downto 0)
    );
end entity seqSqrt;

architecture rtl of seqSqrt is
    signal running  : std_logic := '0';
    signal bitsLeft : natural range 0 to ROOT_BITS := 0;
    signal shiftReg : unsigned(2*ROOT_BITS-1 downto 0) := (others => '0');
    signal partial  : unsigned(ROOT_BITS+1 downto 0) := (others => '0');
    signal rootReg  : unsigned(ROOT_BITS-1 downto 0) := (others => '0');
begin

    busy <= running;
    root <= rootReg;

    process (clk)
        variable candidate : unsigned(ROOT_BITS+1 downto 0);
        variable trial     : unsigned(ROOT_BITS+1 downto 0);
    begin
        if rising_edge(clk) then
            done <= '0';
            if rst = '1' then
                running <= '0';
            elsif running = '0' then
                if start = '1' then
                    running  <= '1';
                    bitsLeft <= ROOT_BITS;
                    shiftReg <= radicand;
                    partial  <= (others => '0');
                    rootReg  <= (others => '0');
                end if;
            else
                candidate := partial(ROOT_BITS-1 downto 0)
                             & shiftReg(2*ROOT_BITS-1 downto 2*ROOT_BITS-2);
                trial     := rootReg & "01";
                if candidate >= trial then
                    partial <= candidate - trial;
                    rootReg <= rootReg(ROOT_BITS-2 downto 0) & '1';
                else
                    partial <= candidate;
                    rootReg <= rootReg(ROOT_BITS-2 downto 0) & '0';
                end if;
                shiftReg <= shiftReg(2*ROOT_BITS-3 downto 0) & "00";
                bitsLeft <= bitsLeft - 1;
                if bitsLeft = 1 then
                    running <= '0';
                    done    <= '1';
                end if;
            end if;
        end if;
    end process;

end architecture rtl;
