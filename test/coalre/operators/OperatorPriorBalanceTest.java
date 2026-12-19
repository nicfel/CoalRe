package coalre.operators;

import coalre.altoperators.NetworkExchange;
import coalre.altoperators.SubNetworkSlide;

import beast.base.inference.Operator;
import beast.base.util.Randomizer;
import coalre.operators.OperatorBalanceHarness.ChainResult;
import coalre.operators.OperatorBalanceHarness.Comparison;
import coalre.operators.OperatorBalanceHarness.Config;
import coalre.operators.OperatorBalanceHarness.OperatorStats;
import coalre.operators.OperatorBalanceHarness.Setup;
import org.junit.Assert;
import org.junit.Test;
import org.junit.runner.RunWith;
import org.junit.runners.Parameterized;

import java.util.ArrayList;
import java.util.Collection;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.function.Function;

/**
 * Statistical detailed-balance test for every network operator.
 *
 * <p>For each operator an MCMC is run that targets only the coalescent with
 * reassortment prior (no data). If the operator's Hastings ratio is correct the
 * chain samples networks from the prior, which is compared with networks drawn
 * directly from the model by an independent simulator. See
 * {@link OperatorBalanceHarness} for the details of what is checked.</p>
 *
 * <p>Operators that cannot reach every network on their own (e.g. height-only
 * moves) are paired with {@link AddRemoveReassortment}, which is itself tested
 * on its own first. The operator under test always gets most of the weight.</p>
 */
@RunWith(Parameterized.class)
public class OperatorPriorBalanceTest {

    /** z-score above which the MCMC and simulated distributions are considered different. */
    static final double Z_THRESHOLD = 4.5;
    static final int N_SIM = 40000;
    static final long BURNIN = 20000;
    static final long N_SAMPLES = 20000;
    static final int THIN = 20;
    static final int CHECK_EVERY = 997;
    static final int N_BATCHES = 40;
    /** The operator under test must accept at least this fraction of proposals. */
    static final double MIN_ACCEPTANCE = 0.005;

    static final Config STANDARD = new Config();
    static final Config TRUNCATED = new Config().truncated(true);

    interface OperatorFactory {
        Operator make(Setup s);
    }

    static class Case {
        final String name;
        final Config config;
        final OperatorFactory factory;
        /** Pair with AddRemoveReassortment so that the chain is irreducible. */
        final boolean withAddRemove;

        Case(String name, Config config, boolean withAddRemove, OperatorFactory factory) {
            this.name = name;
            this.config = config;
            this.factory = factory;
            this.withAddRemove = withAddRemove;
        }

        @Override
        public String toString() {
            return name;
        }
    }

    static Operator addRemove(Setup s) {
        AddRemoveReassortment op = new AddRemoveReassortment();
        op.initByName(s.netArgs("alpha", 1.0, "weight", 1.0));
        op.setID("AddRemoveReassortment");
        return op;
    }

    static List<Case> cases() {
        List<Case> c = new ArrayList<>();
        for (Config cfg : new Config[]{STANDARD, TRUNCATED}) {
            String sfx = cfg.truncated ? " [truncated]" : "";

            c.add(new Case("AddRemoveReassortment" + sfx, cfg, false, OperatorPriorBalanceTest::addRemove));
            c.add(new Case("AddRemoveReassortment(localMove)" + sfx, cfg, false, s -> {
                AddRemoveReassortment op = new AddRemoveReassortment();
                op.initByName(s.netArgs("alpha", 1.0, "localMove", true, "edgeDistance", 3, "weight", 1.0));
                return op;
            }));
            c.add(new Case("DivertSegmentOperator" + sfx, cfg, true, s -> {
                DivertSegmentOperator op = new DivertSegmentOperator();
                op.initByName(s.netArgs("weight", 1.0));
                return op;
            }));
            c.add(new Case("UniformNetworkNodeHeightOperator" + sfx, cfg, true, s -> {
                UniformNetworkNodeHeightOperator op = new UniformNetworkNodeHeightOperator();
                op.initByName(s.netArgs("weight", 1.0));
                return op;
            }));
            c.add(new Case("NetworkScaleOperator" + sfx, cfg, true, s -> {
                NetworkScaleOperator op = new NetworkScaleOperator();
                op.initByName(s.netArgs("scaleFactor", 0.1, "weight", 1.0));
                return op;
            }));
            c.add(new Case("NetworkScaleOperator(rootOnly)" + sfx, cfg, true, s -> {
                NetworkScaleOperator op = new NetworkScaleOperator();
                op.initByName(s.netArgs("scaleRootOnly", true, "scaleFactor", 0.5, "weight", 1.0));
                return op;
            }));
            c.add(new Case("NetworkExchange(narrow)" + sfx, cfg, true, s -> {
                NetworkExchange op = new NetworkExchange();
                op.initByName(s.netArgs("isNarrow", true, "weight", 1.0));
                return op;
            }));
            c.add(new Case("NetworkExchange(wide)" + sfx, cfg, true, s -> {
                NetworkExchange op = new NetworkExchange();
                op.initByName(s.netArgs("isNarrow", false, "weight", 1.0));
                return op;
            }));
            c.add(new Case("SubNetworkSlide" + sfx, cfg, true, s -> {
                SubNetworkSlide op = new SubNetworkSlide();
                op.initByName(s.netArgs("weight", 1.0));
                return op;
            }));
            c.add(new Case("SubNetworkLeap" + sfx, cfg, true, s -> {
                SubNetworkLeap op = new SubNetworkLeap();
                op.initByName(s.netArgs("weight", 1.0));
                return op;
            }));
            c.add(new Case("GibbsOperatorAboveSegmentRoots" + sfx, cfg, true, s -> {
                GibbsOperatorAboveSegmentRoots op = new GibbsOperatorAboveSegmentRoots();
                op.initByName(s.netArgs("coalescentWithReassortment", s.coalescent, "weight", 1.0));
                return op;
            }));
            c.add(new Case("AddRemoveAndResimulate" + sfx, cfg, false, s -> {
                AddRemoveAndResimulate op = new AddRemoveAndResimulate();
                op.initByName(s.netArgs("coalescentWithReassortment", s.coalescent, "weight", 1.0));
                return op;
            }));
            // configurations used by fxtemplates/CoalRe.xml, which differ from the defaults
            c.add(new Case("AddRemoveAndResimulate(divertOneSegment=false)" + sfx, cfg, false, s -> {
                AddRemoveAndResimulate op = new AddRemoveAndResimulate();
                op.initByName(s.netArgs("coalescentWithReassortment", s.coalescent,
                        "divertOneSegment", false, "weight", 1.0));
                return op;
            }));
            c.add(new Case("DivertSegmentOperator(divertOneSegment=true)" + sfx, cfg, true, s -> {
                DivertSegmentOperator op = new DivertSegmentOperator();
                op.initByName(s.netArgs("divertOneSegment", true, "weight", 1.0));
                return op;
            }));
            c.add(new Case("SubNetworkLeap(useEdgeLength)" + sfx, cfg, true, s -> {
                SubNetworkLeap op = new SubNetworkLeap();
                op.initByName(s.netArgs("useEdgeLength", true, "weight", 1.0));
                return op;
            }));
            c.add(new Case("DivertSegmentAndResimulate" + sfx, cfg, true, s -> {
                DivertSegmentAndResimulate op = new DivertSegmentAndResimulate();
                op.initByName(s.netArgs("coalescentWithReassortment", s.coalescent, "weight", 1.0));
                return op;
            }));
            c.add(new Case("NetworkExchangeAndResimulate(narrow)" + sfx, cfg, true, s -> {
                NetworkExchangeAndResimulate op = new NetworkExchangeAndResimulate();
                op.initByName(s.netArgs("coalescentWithReassortment", s.coalescent, "isNarrow", true, "weight", 1.0));
                return op;
            }));
            c.add(new Case("NetworkExchangeAndResimulate(wide)" + sfx, cfg, true, s -> {
                NetworkExchangeAndResimulate op = new NetworkExchangeAndResimulate();
                op.initByName(s.netArgs("coalescentWithReassortment", s.coalescent, "isNarrow", false, "weight", 1.0));
                return op;
            }));
        }
        return c;
    }

    @Parameterized.Parameters(name = "{0}")
    public static Collection<Object[]> parameters() {
        List<Object[]> p = new ArrayList<>();
        for (Case c : cases())
            p.add(new Object[]{c});
        return p;
    }

    private final Case testCase;

    public OperatorPriorBalanceTest(Case testCase) {
        this.testCase = testCase;
    }

    private static final Map<Config, double[][]> simCache = new HashMap<>();

    static synchronized double[][] simulated(Config cfg) {
        return simCache.computeIfAbsent(cfg, k -> {
            Randomizer.setSeed(12345);
            return OperatorBalanceHarness.simulate(k, N_SIM);
        });
    }

    @Test
    public void operatorSamplesPrior() {
        double[][] sim = simulated(testCase.config);

        Randomizer.setSeed(42);
        Setup s = OperatorBalanceHarness.buildSetup(testCase.config);

        List<Operator> ops = new ArrayList<>();
        Operator underTest = testCase.factory.make(s);
        ops.add(underTest);
        double[] weights;
        if (testCase.withAddRemove) {
            ops.add(addRemove(s));
            weights = new double[]{3.0, 1.0};
        } else {
            weights = new double[]{1.0};
        }

        long start = System.currentTimeMillis();
        ChainResult r = OperatorBalanceHarness.runMCMC(s, ops, weights,
                BURNIN, N_SAMPLES, THIN, CHECK_EVERY, null);
        Comparison cmp = OperatorBalanceHarness.compare(r.samples, sim,
                OperatorBalanceHarness.STAT_NAMES, N_BATCHES);

        StringBuilder report = new StringBuilder();
        report.append(String.format(Locale.US, "%n=== %s (%s) — %.1fs ===%n",
                testCase.name, testCase.config, (System.currentTimeMillis() - start) / 1000.0));
        for (OperatorStats os : r.operatorStats)
            report.append("  ").append(os).append('\n');
        cmp.lines.forEach(l -> report.append(l).append('\n'));
        report.append(String.format(Locale.US, "  max |z| = %.2f (%s)%n", cmp.maxAbsZ, cmp.worst));
        System.out.print(report);

        OperatorStats target = r.operatorStats.get(0);
        Assert.assertTrue(testCase.name + " is never accepted (" + target + "); the test would be vacuous."
                        + report,
                target.acceptance() >= MIN_ACCEPTANCE);
        Assert.assertTrue(testCase.name + " does not sample the prior: max |z| = "
                        + String.format(Locale.US, "%.2f", cmp.maxAbsZ) + " for " + cmp.worst + report,
                cmp.maxAbsZ < Z_THRESHOLD);
    }
}
