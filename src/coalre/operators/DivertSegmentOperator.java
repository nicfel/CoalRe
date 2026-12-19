package coalre.operators;

import beast.base.core.Input;
import beast.base.evolution.tree.Node;
import beast.base.util.Randomizer;
import cern.colt.Arrays;
import coalre.network.Network;
import coalre.network.NetworkEdge;
import coalre.network.NetworkNode;

import java.util.ArrayList;
import java.util.BitSet;
import java.util.List;
import java.util.Set;
import java.util.stream.Collectors;

public class DivertSegmentOperator extends EmptyEdgesNetworkOperator {

	public Input<Boolean> divertOneSegmentInput = new Input<>("divertOneSegment",
			"If true, only one segment is diverted", false);

	
	
	@Override
	public double networkProposal() {
		double logHR = 0.0;
		
		List<Integer> sourceEdges = new ArrayList<>();
		for (int i = 0; i < networkEdges.size(); i++) {
			if (networkEdges.get(i).childNode.isReassortment() 
					&& networkEdges.get(i).hasSegments.cardinality() > 0) {
				sourceEdges.add(i);
			}
		}
//
//		List<NetworkEdge> sourceEdges = networkEdges.stream().filter(e -> e.childNode.isReassortment())
//				.filter(e -> e.hasSegments.cardinality() > 0).collect(Collectors.toList());

		if (sourceEdges.isEmpty())
			return Double.NEGATIVE_INFINITY;

		logHR -= Math.log(1.0 / sourceEdges.size());

		NetworkEdge sourceEdge = networkEdges.get(sourceEdges.get(Randomizer.nextInt(sourceEdges.size())));
		NetworkEdge destEdge = getSpouseEdge(sourceEdge);

		BitSet segsToDivert;

		if (divertOneSegmentInput.get()) {
			segsToDivert = getRandomSegment(sourceEdge.hasSegments);
			logHR -= Math.log(1. / sourceEdge.hasSegments.cardinality());
		} else {
			segsToDivert = getRandomUnconditionedSubset(sourceEdge.hasSegments);
			logHR -= getLogUnconditionedSubsetProb(sourceEdge.hasSegments);
		}

		if (segsToDivert.cardinality() == 0)
			return Double.NEGATIVE_INFINITY;

		logHR += divertSegments(destEdge, sourceEdge, segsToDivert);


		if (divertOneSegmentInput.get()) {
			logHR += Math.log(1.0 / destEdge.hasSegments.cardinality());
		} else {
			logHR += getLogUnconditionedSubsetProb(destEdge.hasSegments);
		}
		
		
		int reverseSourceEdgeCount = 0;
		for (int i = 0; i < networkEdges.size(); i++) {
			if (networkEdges.get(i).childNode.isReassortment() && networkEdges.get(i).hasSegments.cardinality() > 0) {
				reverseSourceEdgeCount++;
			}
		}

//
//		int reverseSourceEdgeCount = (int) (networkEdges.stream().filter(e -> e.childNode.isReassortment())
//				.filter(e -> e.hasSegments.cardinality() > 0).count());

		logHR += Math.log(1.0 / reverseSourceEdgeCount);

		return logHR;
	}

	protected double divertSegments(NetworkEdge destEdge, NetworkEdge sourceEdge, BitSet segsToDivert) {
		double logHR = 0.0;

//		System.out.println(network.getExtendedNewickVerbose());
		Integer[] treeChildNodeList = new Integer[network.getSegmentCount()];
		
//		System.out.println(network.getExtendedNewickVerbose(5));
		getTreeNodesDown(sourceEdge, segsToDivert, treeChildNodeList);

		logHR -= addSegmentsToAncestors(destEdge, segsToDivert);
		logHR += removeSegmentsFromAncestors(sourceEdge, segsToDivert);
		
		if (reconnectSegmentTrees(treeChildNodeList, destEdge, segsToDivert))
			return Double.NEGATIVE_INFINITY;



		return logHR;
	}






	/**
	 * Remove segments from this edge and ancestors.
	 *
	 * @param edge         edge at which to start removal
	 * @param segsToRemove segments to remove from edge and ancestors
	 * @return log probability of reverse operation
	 */
	protected double removeSegmentsFromAncestors(NetworkEdge edge, BitSet segsToRemove) {
		double logP = 0.0;

		segsToRemove = (BitSet) segsToRemove.clone();
		segsToRemove.and(edge.hasSegments);

		if (segsToRemove.isEmpty())
			return logP;

		edge.hasSegments.andNot(segsToRemove);

		if (edge.isRootEdge())
			return logP;

		if (edge.parentNode.isReassortment()) {

			logP += Math.log(0.5) * segsToRemove.cardinality();

			logP += removeSegmentsFromAncestors(edge.parentNode.getParentEdges().get(0), segsToRemove);
			logP += removeSegmentsFromAncestors(edge.parentNode.getParentEdges().get(1), segsToRemove);

		} else {
//        	if (segmentTrees.size() > 0) {
//	        	BitSet segsToRemoveLeft = (BitSet) segsToRemove.clone();
//	        	segsToRemoveLeft.and(getSisterEdge(edge).hasSegments);
//	        	// loop over the segsToRemove Left and update the Tree Nodes
//	        	while (segsToRemoveLeft.nextSetBit(0) != -1) {
//					int segIdx = segsToRemoveLeft.nextSetBit(0);
//					// get the corresponding tree node
//					Node treeNode = segmentTrees.get(segIdx).getNode(edge.parentNode.segmentIndices[segIdx]);
//					treeNodes[segIdx] = treeNode;
//					// get the child node index that is does not have number treeNodesIn[segIdx]
//					Node otherChild = treeNode.getChild(0).getNr;
//							
//				}	
//        	}
			segsToRemove.andNot(getSisterEdge(edge).hasSegments);

			logP += removeSegmentsFromAncestors(edge.parentNode.getParentEdges().get(0), segsToRemove);

		}

		return logP;
	}

	/**
	 * Add segments to this edge and ancestors.
	 *
	 * @param edge      edge at which to start addition
	 * @param segsToAdd segments to add to the edge and ancestors
	 * @return log probability of operation
	 */
	protected double addSegmentsToAncestors(NetworkEdge edge, BitSet segsToAdd) {
		double logP = 0.0;

		segsToAdd = (BitSet) segsToAdd.clone();
		segsToAdd.andNot(edge.hasSegments);

		if (segsToAdd.isEmpty())
			return logP;

		edge.hasSegments.or(segsToAdd);

		if (edge.isRootEdge())
			return logP;

		if (edge.parentNode.isReassortment()) {

			BitSet segsToAddLeft = new BitSet();
			BitSet segsToAddRight = new BitSet();

			for (int segIdx = segsToAdd.nextSetBit(0); segIdx != -1; segIdx = segsToAdd.nextSetBit(segIdx + 1)) {
				if (Randomizer.nextBoolean())
					segsToAddLeft.set(segIdx);
				else
					segsToAddRight.set(segIdx);

				logP += Math.log(0.5);
			}

			logP += addSegmentsToAncestors(edge.parentNode.getParentEdges().get(0), segsToAddLeft);
			logP += addSegmentsToAncestors(edge.parentNode.getParentEdges().get(1), segsToAddRight);

		} else {

			logP += addSegmentsToAncestors(edge.parentNode.getParentEdges().get(0), segsToAdd);
		}

		return logP;
	}

	protected BitSet getRandomUnconditionedSubset(BitSet sourceSegments) {
		BitSet destSegments = new BitSet();

		destSegments.clear();

		for (int segIdx = sourceSegments.nextSetBit(0); segIdx != -1; segIdx = sourceSegments.nextSetBit(segIdx + 1)) {

			if (Randomizer.nextBoolean())
				destSegments.set(segIdx);
		}

		return destSegments;
	}

	protected double getLogUnconditionedSubsetProb(BitSet sourceSegments) {
		return sourceSegments.cardinality() * Math.log(0.5);
	}
	
    protected double getLogConditionedSubsetProb(BitSet sourceSegments, BitSet chosenSubset, double binomProb) {

        if (sourceSegments.cardinality() < 2) {
            return Double.NEGATIVE_INFINITY;
        }

        // Let n be the total number of possible segments in sourceSegments,
        // and k be the number actually chosen in the subset.
        int n = sourceSegments.cardinality();
        int k = chosenSubset.cardinality();


        // Fully correct conditional log-probability:
        //    log( p^k * (1-p)^(n-k) )  -  log( 1 - p^n - (1-p)^n )
        // =  k*log(p) + (n-k)*log(1-p) - log( 1 - p^n - (1-p)^n )
        double logProb = k * Math.log(binomProb)
                       + (n - k) * Math.log(1.0 - binomProb)
                       - Math.log(1.0 - Math.pow(binomProb, n) - Math.pow(1.0 - binomProb, n));

        return logProb;
    }
    
    protected BitSet getRandomConditionedSubset(BitSet sourceSegments, double binomProb) {

        if (sourceSegments.cardinality() < 2) {
            return null;
        }

        BitSet destSegments = new BitSet();

        do {
            destSegments.clear();

            for (int segIdx = sourceSegments.nextSetBit(0);
                 segIdx != -1;
                 segIdx = sourceSegments.nextSetBit(segIdx + 1)) {

                // Now pick each segment with probability 0.1
                if (Randomizer.nextDouble() < binomProb) {
                    destSegments.set(segIdx);
                }
            }

        } while (destSegments.cardinality() == 0
                || destSegments.cardinality() == sourceSegments.cardinality());
//        System.out.println(destSegments + " " + sourceSegments);
        return destSegments;
    }

	protected BitSet getRandomSegment(BitSet hasSegments) {
		// pick a random segment to divert.
		BitSet segsToDivert = new BitSet();
		segsToDivert.clear();

		int segToDivert = Randomizer.nextInt(hasSegments.cardinality());
		int segIdx = hasSegments.nextSetBit(0);
		for (int i = 0; i < segToDivert; i++) {
			segIdx = hasSegments.nextSetBit(segIdx + 1);
		}
		segsToDivert.set(segIdx);
		return segsToDivert;
	}

}
