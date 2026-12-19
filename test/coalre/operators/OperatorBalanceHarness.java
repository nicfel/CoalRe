package coalre.operators;

import beast.base.evolution.alignment.Taxon;
import beast.base.evolution.alignment.TaxonSet;
import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.TraitSet;
import beast.base.evolution.tree.Tree;
import beast.base.evolution.tree.coalescent.ConstantPopulation;
import beast.base.inference.CompoundDistribution;
import beast.base.inference.Distribution;
import beast.base.inference.Operator;
import beast.base.inference.OperatorSchedule;
import beast.base.inference.State;
import beast.base.inference.StateNode;
import beast.base.inference.parameter.RealParameter;
import beast.base.util.Randomizer;
import coalre.distribution.CoalescentWithReassortment;
import coalre.distribution.NetworkIntervals;
import coalre.network.Network;
import coalre.network.NetworkEdge;
import coalre.network.NetworkNode;
import coalre.network.SegmentTreeInitializer;
import coalre.statistics.NetworkStatsLogger;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.function.Function;

/**
 * Test harness for checking that network operators satisfy detailed balance.
 *
 * <p>The idea: with no sequence data the posterior is just the coalescent with
 * reassortment prior. An MCMC whose operators report correct Hastings ratios
 * then samples networks from exactly the distribution produced by forward
 * simulation of the coalescent with reassortment. The harness therefore</p>
 * <ol>
 *     <li>draws iid networks with an independent simulator ({@link #simulate}),</li>
 *     <li>runs a real BEAST MCMC (same store/restore/accept/reject sequence as
 *     {@link beast.base.inference.MCMC}) targeting only the prior
 *     ({@link #runMCMC}), and</li>
 *     <li>compares summary statistics of both samples ({@link #compare}).</li>
 * </ol>
 *
 * <p>While the chain runs it additionally checks that the cached posterior equals
 * a full recalculation, that the segment trees in the state match the segment
 * trees embedded in the network, and that the network contains no empty edges.
 * These catch store/restore and bookkeeping bugs that may not (yet) show up as
 * a distributional difference.</p>
 *
 * <p>Two model variants are supported: the plain coalescent with reassortment,
 * and the "truncated" variant (maxHeightRatio=1, redFactor=0) in which no
 * reassortment happens above the root of the oldest segment tree.</p>
 */
public class OperatorBalanceHarness {

    /* ------------------------------------------------------------------ */
    /* Model configuration                                                 */
    /* ------------------------------------------------------------------ */

    public static class Config {
        public double[] tipHeights = {0.0, 0.1, 0.2, 0.3, 0.4};
        public int nSegments = 4;
        public double reassortmentRate = 1.0;
        public double popSize = 1.0;
        /** If true: maxHeightRatio=1, redFactor=0 (no reassortment above loci MRCA). */
        public boolean truncated = false;

        public Config segments(int n) { nSegments = n; return this; }
        public Config rate(double r) { reassortmentRate = r; return this; }
        public Config truncated(boolean t) { truncated = t; return this; }
        public Config tips(double... h) { tipHeights = h; return this; }

        @Override
        public String toString() {
            return String.format(Locale.US, "%d taxa, %d segments, rho=%.2f, Ne=%.2f%s",
                    tipHeights.length, nSegments, reassortmentRate, popSize,
                    truncated ? ", truncated (maxHeightRatio=1, redFactor=0)" : "");
        }
    }

    /** Everything an operator under test may need to be wired up. */
    public static class Setup {
        public Config config;
        public TaxonSet taxonSet;
        public TraitSet traitSet;
        public Network network;
        public List<Tree> segmentTrees;
        public RealParameter popSizeParam;
        public RealParameter reassortmentRateParam;
        public ConstantPopulation popModel;
        public NetworkIntervals networkIntervals;
        public CoalescentWithReassortment coalescent;
        /** Additional state nodes required by an operator (e.g. scaled parameters). */
        public List<StateNode> extraStateNodes = new ArrayList<>();
        /** Additional prior terms required by an operator. */
        public List<Distribution> extraPriors = new ArrayList<>();

        /** Inputs common to every NetworkOperator: network + segment trees. */
        public Object[] netArgs(Object... extra) {
            List<Object> args = new ArrayList<>();
            args.add("network");
            args.add(network);
            for (Tree t : segmentTrees) {
                args.add("segmentTree");
                args.add(t);
            }
            args.addAll(Arrays.asList(extra));
            return args.toArray();
        }
    }

    public static Setup buildSetup(Config config) {
        Setup s = new Setup();
        s.config = config;

        List<Taxon> taxa = new ArrayList<>();
        StringBuilder dates = new StringBuilder();
        for (int i = 0; i < config.tipHeights.length; i++) {
            taxa.add(new Taxon("t" + i));
            if (i > 0) dates.append(",");
            dates.append("t").append(i).append("=").append(config.tipHeights[i]);
        }
        s.taxonSet = new TaxonSet(taxa);
        s.traitSet = new TraitSet();
        s.traitSet.initByName("traitname", "date-backward", "taxa", s.taxonSet,
                "value", dates.toString());

        s.network = new Network(simulateRootEdge(config, s.taxonSet));
        s.network.setID("network");

        s.segmentTrees = new ArrayList<>();
        for (int seg = 0; seg < config.nSegments; seg++) {
            Tree tree = new Tree();
            tree.initByName("trait", s.traitSet, "taxonset", s.taxonSet);
            tree.setID("seg" + seg);
            s.segmentTrees.add(tree);
        }
        SegmentTreeInitializer init = new SegmentTreeInitializer();
        init.initByName("network", s.network, "segmentTree", s.segmentTrees);
        init.initStateNodes();
        s.network.segmentTreesNeedInit = false;

        s.popSizeParam = new RealParameter(String.valueOf(config.popSize));
        s.popSizeParam.setID("popSize");
        s.reassortmentRateParam = new RealParameter(String.valueOf(config.reassortmentRate));
        s.reassortmentRateParam.setID("reassortmentRate");

        s.popModel = new ConstantPopulation();
        s.popModel.initByName("popSize", s.popSizeParam);

        s.networkIntervals = new NetworkIntervals();
        s.networkIntervals.initByName("network", s.network);

        s.coalescent = new CoalescentWithReassortment();
        if (config.truncated) {
            s.coalescent.initByName("networkIntervals", s.networkIntervals,
                    "reassortmentRate", s.reassortmentRateParam,
                    "populationModel", s.popModel,
                    "maxHeightRatio", 1.0, "redFactor", 0.0);
        } else {
            s.coalescent.initByName("networkIntervals", s.networkIntervals,
                    "reassortmentRate", s.reassortmentRateParam,
                    "populationModel", s.popModel);
        }
        s.coalescent.setID("coalescentWithReassortment");

        return s;
    }

    /* ------------------------------------------------------------------ */
    /* Independent forward simulator                                       */
    /* ------------------------------------------------------------------ */

    /**
     * Forward-in-time (i.e. backwards from the tips) simulation of the
     * coalescent with reassortment, with constant Ne and reassortment rate.
     * In the truncated variant, reassortment stops once every segment has
     * reached its MRCA (which is exactly the density used with
     * maxHeightRatio=1, redFactor=0).
     *
     * Deliberately independent of {@link coalre.simulator.SimulatedCoalescentNetwork}
     * so that the test does not share code with the package under test.
     */
    static NetworkEdge simulateRootEdge(Config config, TaxonSet taxonSet) {
        int nSeg = config.nSegments;
        List<NetworkNode> samples = new ArrayList<>();
        for (int i = 0; i < config.tipHeights.length; i++) {
            NetworkNode n = new NetworkNode();
            n.setTaxonLabel("t" + i);
            n.setTaxonIndex(taxonSet.getTaxonIndex("t" + i));
            n.setHeight(config.tipHeights[i]);
            samples.add(n);
        }
        samples.sort(Comparator.comparingDouble(NetworkNode::getHeight));

        List<NetworkEdge> lineages = new ArrayList<>();
        double t = 0.0;
        int nextSample = 0;
        while (lineages.size() > 1 || nextSample < samples.size()) {
            int k = lineages.size();
            boolean reassortmentAllowed = !config.truncated || !allSegmentsCoalesced(lineages, nSeg, nextSample < samples.size());
            double coalRate = 0.5 * k * (k - 1) / config.popSize;
            double reaRate = reassortmentAllowed ? k * config.reassortmentRate : 0.0;
            double totalRate = coalRate + reaRate;
            double dt = totalRate > 0 ? Randomizer.nextExponential(totalRate) : Double.POSITIVE_INFINITY;
            double tSample = nextSample < samples.size() ? samples.get(nextSample).getHeight() : Double.POSITIVE_INFINITY;

            if (t + dt >= tSample) {
                t = tSample;
                NetworkNode n = samples.get(nextSample++);
                BitSet segs = new BitSet();
                segs.set(0, nSeg);
                NetworkEdge e = new NetworkEdge(null, n, segs);
                n.addParentEdge(e);
                lineages.add(e);
                continue;
            }

            t += dt;
            if (Randomizer.nextDouble() * totalRate < coalRate) {
                int i = Randomizer.nextInt(k);
                int j;
                do { j = Randomizer.nextInt(k); } while (j == i);
                NetworkEdge a = lineages.get(i), b = lineages.get(j);
                NetworkNode node = new NetworkNode();
                node.setHeight(t).addChildEdge(a).addChildEdge(b);
                a.parentNode = node;
                b.parentNode = node;
                BitSet segs = new BitSet();
                segs.or(a.hasSegments);
                segs.or(b.hasSegments);
                NetworkEdge e = new NetworkEdge(null, node, segs);
                node.addParentEdge(e);
                lineages.remove(a);
                lineages.remove(b);
                lineages.add(e);
            } else {
                NetworkEdge e = lineages.get(Randomizer.nextInt(k));
                BitSet left = new BitSet(), right = new BitSet();
                for (int seg = e.hasSegments.nextSetBit(0); seg >= 0; seg = e.hasSegments.nextSetBit(seg + 1)) {
                    if (Randomizer.nextBoolean()) left.set(seg);
                    else right.set(seg);
                }
                if (left.isEmpty() || right.isEmpty())
                    continue; // unobservable reassortment
                NetworkNode node = new NetworkNode();
                node.setHeight(t).addChildEdge(e);
                e.parentNode = node;
                NetworkEdge l = new NetworkEdge(null, node, left);
                NetworkEdge r = new NetworkEdge(null, node, right);
                node.addParentEdge(l);
                node.addParentEdge(r);
                lineages.remove(e);
                lineages.add(l);
                lineages.add(r);
            }
        }
        return lineages.get(0);
    }

    private static boolean allSegmentsCoalesced(List<NetworkEdge> lineages, int nSeg, boolean samplesRemaining) {
        if (samplesRemaining)
            return false;
        for (int seg = 0; seg < nSeg; seg++) {
            int count = 0;
            for (NetworkEdge e : lineages)
                if (e.hasSegments.get(seg)) count++;
            if (count > 1)
                return false;
        }
        return true;
    }

    /* ------------------------------------------------------------------ */
    /* Summary statistics                                                  */
    /* ------------------------------------------------------------------ */

    public static final String[] STAT_NAMES = {
            "reassortmentCount", "networkHeight", "networkLength", "lociMRCA",
            "seg0Height", "seg0Length", "seg1Height"};

    static double[] stats(Network network) {
        double[] seg0 = segmentTreeHeightAndLength(network, 0);
        double[] seg1 = segmentTreeHeightAndLength(network, Math.min(1, network.getSegmentCount() - 1));
        return new double[]{
                NetworkStatsLogger.getReassortmentCount(network),
                NetworkStatsLogger.getTotalHeight(network),
                NetworkStatsLogger.getTotalEdgeLength(network),
                NetworkStatsLogger.getLociMRCA(network),
                seg0[0], seg0[1], seg1[0]};
    }

    /** Root height and total branch length of the segment tree embedded in the network. */
    static double[] segmentTreeHeightAndLength(Network network, int seg) {
        List<double[]> nodes = new ArrayList<>(); // {height}
        double[] length = {0.0};
        embeddedTree(network.getRootEdge().childNode, seg, nodes, new HashMap<>(), length);
        double rootHeight = 0;
        for (double[] n : nodes) rootHeight = Math.max(rootHeight, n[0]);
        return new double[]{rootHeight, length[0]};
    }

    /**
     * Walks the segment tree embedded in the network below the given node.
     * Returns {height of the closest segment tree node below (or at) node}.
     */
    private static double embeddedTree(NetworkNode node, int seg, List<double[]> coalNodes,
                                       Map<NetworkNode, Double> memo, double[] length) {
        if (node.isLeaf())
            return node.getHeight();
        List<Double> childHeights = new ArrayList<>();
        for (NetworkEdge child : node.getChildEdges()) {
            if (child.hasSegments.get(seg))
                childHeights.add(embeddedTree(child.childNode, seg, coalNodes, memo, length));
        }
        if (childHeights.size() == 2) {
            coalNodes.add(new double[]{node.getHeight()});
            for (double h : childHeights)
                length[0] += node.getHeight() - h;
            return node.getHeight();
        }
        if (childHeights.size() == 1)
            return childHeights.get(0);
        throw new IllegalStateException("segment " + seg + " traced to a node that does not carry it");
    }

    /* ------------------------------------------------------------------ */
    /* Consistency checks                                                  */
    /* ------------------------------------------------------------------ */

    /**
     * Checks that the network is well formed and that each segment tree in
     * the state is identical (topology + heights) to the one embedded in the
     * network. Returns null if consistent, otherwise a description.
     */
    static String checkConsistency(Setup s) {
        Network network = s.network;
        for (NetworkEdge e : network.getEdges()) {
            if (e.hasSegments.isEmpty())
                return "network contains an empty edge (no segments) above node at height " + e.childNode.getHeight();
            if (!e.isRootEdge() && e.parentNode.getHeight() < e.childNode.getHeight())
                return "network edge with negative length";
        }
        for (NetworkNode n : network.getNodes()) {
            if (n.isReassortment()) {
                BitSet union = new BitSet(), inter = (BitSet) n.getParentEdges().get(0).hasSegments.clone();
                for (NetworkEdge p : n.getParentEdges()) union.or(p.hasSegments);
                inter.and(n.getParentEdges().get(1).hasSegments);
                if (!union.equals(n.getChildEdges().get(0).hasSegments))
                    return "segments of reassortment node parents do not add up to child segments";
                if (!inter.isEmpty())
                    return "both parents of a reassortment node carry the same segment";
            } else if (n.isCoalescence()) {
                BitSet union = new BitSet();
                for (NetworkEdge c : n.getChildEdges()) union.or(c.hasSegments);
                if (!union.equals(n.getParentEdges().get(0).hasSegments))
                    return "segments above coalescent node are not the union of the children";
            }
        }

        for (int seg = 0; seg < s.segmentTrees.size(); seg++) {
            Map<String, Double> fromNetwork = new HashMap<>();
            cladesInNetwork(network.getRootEdge().childNode, seg, fromNetwork);
            Map<String, Double> fromTree = new HashMap<>();
            cladesInTree(s.segmentTrees.get(seg).getRoot(), fromTree);
            if (!fromNetwork.keySet().equals(fromTree.keySet()))
                return "topology of segment tree " + seg + " differs from network: tree="
                        + s.segmentTrees.get(seg).getRoot().toNewick() + " network="
                        + network.getExtendedNewickVerbose();
            for (String clade : fromNetwork.keySet())
                if (Math.abs(fromNetwork.get(clade) - fromTree.get(clade)) > 1e-8)
                    return "height of clade " + clade + " in segment tree " + seg + " differs from network: "
                            + fromTree.get(clade) + " vs " + fromNetwork.get(clade);
        }
        return null;
    }

    private static List<String> cladesInNetwork(NetworkNode node, int seg, Map<String, Double> out) {
        if (node.isLeaf())
            return new ArrayList<>(List.of(node.getTaxonLabel()));
        List<List<String>> kids = new ArrayList<>();
        for (NetworkEdge child : node.getChildEdges())
            if (child.hasSegments.get(seg))
                kids.add(cladesInNetwork(child.childNode, seg, out));
        List<String> all = new ArrayList<>();
        kids.forEach(all::addAll);
        if (kids.size() == 2) {
            all.sort(String::compareTo);
            out.put(String.join(",", all), node.getHeight());
        }
        return all;
    }

    private static List<String> cladesInTree(Node node, Map<String, Double> out) {
        if (node.isLeaf())
            return new ArrayList<>(List.of(node.getID()));
        List<String> all = new ArrayList<>();
        for (Node c : node.getChildren())
            all.addAll(cladesInTree(c, out));
        all.sort(String::compareTo);
        out.put(String.join(",", all), node.getHeight());
        return all;
    }

    /* ------------------------------------------------------------------ */
    /* MCMC                                                                */
    /* ------------------------------------------------------------------ */

    public static class OperatorStats {
        public final String name;
        public long proposed, accepted, failed;
        OperatorStats(String name) { this.name = name; }
        public double acceptance() { return proposed == 0 ? 0 : accepted / (double) proposed; }
        @Override
        public String toString() {
            return String.format(Locale.US, "%s: %d proposed, %.3f accepted, %.3f invalid",
                    name, proposed, acceptance(), proposed == 0 ? 0 : failed / (double) proposed);
        }
    }

    public static class ChainResult {
        public double[][] samples; // [sample][stat]
        public List<OperatorStats> operatorStats = new ArrayList<>();
        public List<double[]> extra = new ArrayList<>();
    }

    /**
     * Runs MCMC on the prior with the given (operator, weight) pairs, mirroring
     * the propose/accept/reject logic of beast.base.inference.MCMC.
     *
     * @param extraStats optional additional statistics recorded with each sample
     */
    public static ChainResult runMCMC(Setup s, List<Operator> operators, double[] weights,
                                      long burnin, long nSamples, int thin, int checkEvery,
                                      Function<Setup, double[]> extraStats) {
        List<StateNode> stateNodes = new ArrayList<>();
        stateNodes.add(s.network);
        stateNodes.addAll(s.segmentTrees);
        stateNodes.add(s.popSizeParam);
        stateNodes.add(s.reassortmentRateParam);
        for (StateNode sn : s.extraStateNodes)
            if (!stateNodes.contains(sn)) stateNodes.add(sn);
        State state = new State();
        state.initByName("stateNode", stateNodes);

        List<Distribution> priors = new ArrayList<>();
        priors.add(s.coalescent);
        priors.addAll(s.extraPriors);
        CompoundDistribution posterior = new CompoundDistribution();
        posterior.initByName("distribution", priors);
        posterior.setID("posterior");

        state.initialise();
        state.setPosterior(posterior);
        state.setEverythingDirty(true);
        double oldLogP = state.robustlyCalcPosterior(posterior);
        if (!Double.isFinite(oldLogP))
            throw new IllegalStateException("Initial state has non-finite posterior " + oldLogP
                    + ": " + s.network.getExtendedNewickVerbose());

        String initProblem = checkConsistency(s);
        if (initProblem != null)
            throw new IllegalStateException("Initial state inconsistent: " + initProblem);

        // operators need a schedule for accept()/reject() bookkeeping and tuning
        OperatorSchedule schedule = new OperatorSchedule();
        schedule.initByName("operator", operators);

        double totalWeight = Arrays.stream(weights).sum();
        ChainResult result = new ChainResult();
        for (Operator op : operators)
            result.operatorStats.add(new OperatorStats(op.getClass().getSimpleName()
                    + (op.getID() != null ? "(" + op.getID() + ")" : "")));

        long totalSteps = burnin + nSamples * thin;
        result.samples = new double[(int) nSamples][];
        int sampleIdx = 0;

        for (long step = 0; step < totalSteps; step++) {
            boolean inBurnin = step < burnin;
            state.store(step);

            int opIdx = 0;
            double u = Randomizer.nextDouble() * totalWeight;
            while (u > weights[opIdx] && opIdx < weights.length - 1) {
                u -= weights[opIdx];
                opIdx++;
            }
            Operator op = operators.get(opIdx);
            OperatorStats opStats = result.operatorStats.get(opIdx);

            double logHR;
            try {
                logHR = op.proposal();
            } catch (RuntimeException ex) {
                throw new AssertionError("Operator " + opStats.name + " threw an exception at step " + step
                        + " on network " + safeNewick(s), ex);
            }
            if (logHR == Double.POSITIVE_INFINITY && s.network.segmentTreesNeedInit) {
                // never happens here: segment trees are initialised before the chain starts
                throw new IllegalStateException("segment trees not initialised");
            }
            if (Double.isNaN(logHR))
                throw new AssertionError("Operator " + opStats.name + " returned NaN Hastings ratio at step " + step);
            if (!inBurnin) opStats.proposed++;

            double logAlpha = Double.NEGATIVE_INFINITY;
            if (logHR != Double.NEGATIVE_INFINITY) {
                if (op.requiresStateInitialisation()) {
                    state.storeCalculationNodes();
                    state.checkCalculationNodesDirtiness();
                }
                double newLogP = posterior.calculateLogP();
                logAlpha = newLogP - oldLogP + logHR;
                if (logAlpha >= 0 || Randomizer.nextDouble() < Math.exp(logAlpha)) {
                    oldLogP = newLogP;
                    state.acceptCalculationNodes();
                    if (!inBurnin) opStats.accepted++;
                    op.accept();
                } else {
                    op.reject(newLogP == Double.NEGATIVE_INFINITY ? -1 : 0);
                    state.restore();
                    state.restoreCalculationNodes();
                }
                state.setEverythingDirty(false);
            } else {
                if (!inBurnin) opStats.failed++;
                op.reject(-2);
                state.restore();
                if (!op.requiresStateInitialisation()) {
                    state.setEverythingDirty(false);
                    state.restoreCalculationNodes();
                }
            }
            if (inBurnin && Double.isFinite(logAlpha))
                op.optimize(logAlpha); // tune during burn-in only, so the sampling phase is a proper Markov chain

            if (checkEvery > 0 && step % checkEvery == 0) {
                double recalculated = state.robustlyCalcPosterior(posterior);
                if (Math.abs(recalculated - oldLogP) > 1e-6 * Math.max(1.0, Math.abs(oldLogP)))
                    throw new AssertionError(String.format(Locale.US,
                            "Posterior incorrectly cached after operator %s at step %d: cached %.10f, recalculated %.10f. Network: %s",
                            opStats.name, step, oldLogP, recalculated, safeNewick(s)));
                String problem = checkConsistency(s);
                if (problem != null)
                    throw new AssertionError("State inconsistent after operator " + opStats.name
                            + " at step " + step + ": " + problem);
            }

            if (!inBurnin && (step - burnin + 1) % thin == 0) {
                double[] st = stats(s.network);
                if (extraStats != null) {
                    double[] ex = extraStats.apply(s);
                    double[] all = Arrays.copyOf(st, st.length + ex.length);
                    System.arraycopy(ex, 0, all, st.length, ex.length);
                    st = all;
                }
                result.samples[sampleIdx++] = st;
            }
        }
        return result;
    }

    private static String safeNewick(Setup s) {
        try {
            return s.network.getExtendedNewickVerbose();
        } catch (Exception e) {
            return "<unprintable network: " + e + ">";
        }
    }

    /** Draws n iid networks from the model and returns their summary statistics. */
    public static double[][] simulate(Config config, int n) {
        Setup tmp = new Setup();
        List<Taxon> taxa = new ArrayList<>();
        for (int i = 0; i < config.tipHeights.length; i++) taxa.add(new Taxon("t" + i));
        TaxonSet taxonSet = new TaxonSet(taxa);
        double[][] out = new double[n][];
        for (int i = 0; i < n; i++)
            out[i] = stats(new Network(simulateRootEdge(config, taxonSet)));
        return out;
    }

    /* ------------------------------------------------------------------ */
    /* Statistics                                                          */
    /* ------------------------------------------------------------------ */

    public static class Comparison {
        public final List<String> lines = new ArrayList<>();
        public double maxAbsZ = 0;
        public String worst = "";
    }

    /**
     * Compares MCMC samples (autocorrelated; standard errors from batch means)
     * with iid simulated samples. For every statistic it tests the mean and the
     * probabilities of exceeding the simulated 25%, 50% and 75% quantiles, so that
     * differences in shape are caught as well as differences in location.
     */
    public static Comparison compare(double[][] mcmc, double[][] sim, String[] names, int nBatches) {
        Comparison c = new Comparison();
        int nStats = names.length;
        for (int k = 0; k < nStats; k++) {
            double[] x = column(mcmc, k);
            double[] y = column(sim, k);
            double[] ySorted = y.clone();
            Arrays.sort(ySorted);
            if (ySorted[0] == ySorted[ySorted.length - 1] && x.length > 0) {
                // degenerate statistic (e.g. a fixed tip height): must agree exactly
                for (double v : x)
                    if (Math.abs(v - ySorted[0]) > 1e-9) {
                        c.maxAbsZ = Double.POSITIVE_INFINITY;
                        c.worst = names[k] + " should be constant " + ySorted[0] + " but MCMC produced " + v;
                    }
                continue;
            }
            check(c, names[k] + " mean", x, y, nBatches);
            for (double q : new double[]{0.25, 0.5, 0.75}) {
                double threshold = ySorted[(int) (q * (ySorted.length - 1))];
                check(c, String.format(Locale.US, "%s P(>q%.0f)", names[k], q * 100),
                        indicator(x, threshold), indicator(y, threshold), nBatches);
            }
        }
        return c;
    }

    private static void check(Comparison c, String label, double[] x, double[] y, int nBatches) {
        double mx = mean(x), my = mean(y);
        double seX = batchMeansSE(x, nBatches);
        double seY = Math.sqrt(variance(y) / y.length);
        double se = Math.sqrt(seX * seX + seY * seY);
        double z = se > 0 ? (mx - my) / se : (mx == my ? 0 : Double.POSITIVE_INFINITY);
        c.lines.add(String.format(Locale.US, "  %-26s mcmc=%9.4f  sim=%9.4f  z=%6.2f", label, mx, my, z));
        if (Math.abs(z) > c.maxAbsZ) {
            c.maxAbsZ = Math.abs(z);
            c.worst = label;
        }
    }

    static double[] column(double[][] m, int k) {
        double[] out = new double[m.length];
        for (int i = 0; i < m.length; i++) out[i] = m[i][k];
        return out;
    }

    static double[] indicator(double[] x, double threshold) {
        double[] out = new double[x.length];
        for (int i = 0; i < x.length; i++) out[i] = x[i] > threshold ? 1 : 0;
        return out;
    }

    static double mean(double[] x) {
        double m = 0;
        for (double v : x) m += v;
        return m / x.length;
    }

    static double variance(double[] x) {
        double m = mean(x), v = 0;
        for (double d : x) v += (d - m) * (d - m);
        return v / (x.length - 1);
    }

    static double batchMeansSE(double[] x, int nBatches) {
        int batchSize = x.length / nBatches;
        double[] bm = new double[nBatches];
        for (int b = 0; b < nBatches; b++) {
            double sum = 0;
            for (int i = b * batchSize; i < (b + 1) * batchSize; i++) sum += x[i];
            bm[b] = sum / batchSize;
        }
        return Math.sqrt(variance(bm) / nBatches);
    }
}
