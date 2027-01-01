--============================================================================
-- tbArithmetic - Exact check of seqDivider and seqSqrt.
--
-- The results are checked against their definition, without rounding:
--   numerator = quotient*denominator + remainder,  remainder < denominator
--   root^2 <= radicand < (root+1)^2
--============================================================================
library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use work.starTestPkg.all;

entity tbArithmetic is
end entity tbArithmetic;

architecture sim of tbArithmetic is
    constant NUM_BITS  : positive := 49;
    constant DEN_BITS  : positive := 27;
    constant ROOT_BITS : positive := 27;
    constant RUNS      : positive := 3000;

    signal clk      : std_logic := '0';
    signal rst      : std_logic := '1';
    signal finished : boolean := false;

    signal divStart, divDone, divBusy : std_logic := '0';
    signal num, quo : unsigned(NUM_BITS-1 downto 0) := (others => '0');
    signal den, rmd : unsigned(DEN_BITS-1 downto 0) := (others => '0');

    signal rootStart, rootDone, rootBusy : std_logic := '0';
    signal radicand : unsigned(2*ROOT_BITS-1 downto 0) := (others => '0');
    signal root     : unsigned(ROOT_BITS-1 downto 0) := (others => '0');

    shared variable random : randomType;
begin

    clk <= not clk after 5 ns when not finished else '0';

    divider : entity work.seqDivider
        generic map (NUM_BITS => NUM_BITS, DEN_BITS => DEN_BITS)
        port map (clk, rst, divStart, num, den, divBusy, divDone, quo, rmd);

    squareRoot : entity work.seqSqrt
        generic map (ROOT_BITS => ROOT_BITS)
        port map (clk, rst, rootStart, radicand, rootBusy, rootDone, root);

    stimulus : process
        procedure checkDivision(n : unsigned(NUM_BITS-1 downto 0); d : unsigned(DEN_BITS-1 downto 0)) is
            variable clocks : natural := 0;
        begin
            num <= n;
            den <= d;
            divStart <= '1';
            wait until rising_edge(clk);
            divStart <= '0';
            num <= not n;  -- the inputs must have been stored
            den <= not d;
            loop
                wait until rising_edge(clk);
                clocks := clocks + 1;
                exit when divDone = '1';
                assert clocks <= NUM_BITS+1 report "divider does not finish" severity failure;
            end loop;
            if d = 0 then
                assert quo = (quo'range => '1') report "division by zero" severity failure;
            else
                assert rmd < d and resize(quo*d, NUM_BITS+DEN_BITS) + rmd = n
                    report "wrong division" severity failure;
            end if;
        end procedure;

        procedure checkRoot(value : unsigned(2*ROOT_BITS-1 downto 0)) is
            variable above  : unsigned(ROOT_BITS downto 0);
            variable clocks : natural := 0;
        begin
            radicand <= value;
            rootStart <= '1';
            wait until rising_edge(clk);
            rootStart <= '0';
            radicand <= not value;
            loop
                wait until rising_edge(clk);
                clocks := clocks + 1;
                exit when rootDone = '1';
                assert clocks <= ROOT_BITS+1 report "square root does not finish" severity failure;
            end loop;
            above := resize(root, ROOT_BITS+1) + 1;
            assert root*root <= value and above*above > value
                report "wrong square root" severity failure;
        end procedure;

        variable n : unsigned(NUM_BITS-1 downto 0);
        variable d : unsigned(DEN_BITS-1 downto 0);
        variable s : unsigned(2*ROOT_BITS-1 downto 0);
        variable e : unsigned(ROOT_BITS-1 downto 0);
    begin
        random.seed(1);
        wait until rising_edge(clk);
        wait until rising_edge(clk);
        rst <= '0';

        -- Corner cases: zero, one, the largest values and equal operands.
        checkDivision((others => '0'), to_unsigned(1, DEN_BITS));
        checkDivision((others => '1'), to_unsigned(1, DEN_BITS));
        checkDivision((others => '1'), (others => '1'));
        checkDivision((others => '0'), (others => '1'));
        checkDivision(to_unsigned(12345, NUM_BITS), to_unsigned(12345, DEN_BITS));
        checkDivision(to_unsigned(12344, NUM_BITS), to_unsigned(12345, DEN_BITS));
        checkDivision(to_unsigned(77, NUM_BITS), (others => '0'));
        checkRoot((others => '0'));
        checkRoot(to_unsigned(1, 2*ROOT_BITS));
        checkRoot((others => '1'));

        for i in 1 to RUNS loop
            -- Random shifts cover the small values too.
            n := shift_right(random.bits(NUM_BITS), integer(random.uniformReal*real(NUM_BITS-1)));
            d := shift_right(random.bits(DEN_BITS), integer(random.uniformReal*real(DEN_BITS-1)));
            checkDivision(n, d);
            s := shift_right(random.bits(2*ROOT_BITS), integer(random.uniformReal*real(2*ROOT_BITS-1)));
            checkRoot(s);
            -- Perfect squares and the value just below them.
            e := random.bits(ROOT_BITS);
            checkRoot(e*e);
            if e > 0 then
                checkRoot(e*e - 1);
            end if;
        end loop;

        report "PASS tbArithmetic: " & integer'image(RUNS) & " random divisions and "
               & integer'image(3*RUNS) & " random roots, all exact";
        finished <= true;
        wait;
    end process stimulus;

end architecture sim;
