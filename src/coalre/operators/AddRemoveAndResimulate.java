package coalre.operators;

import beast.base.core.Input;
import beast.base.util.Randomizer;
import coalre.distribution.CoalescentWithReassortment;
import coalre.distribution.NetworkEvent;
import coalre.network.NetworkEdge;
import coalre.network.NetworkNode;
import java.util.*;
import java.util.stream.Collectors;

public class AddRemoveAndResimulate extends DivertSegmentAndResimulate {

	public Input<Boolean> randomlySampleAttachmentEdgeInput = new Input<>("randomlySampleAttachmentEdge",
			"Randomly sample edge to attach to", true);

	public Input<Double> alphaInput = new Input<>("alpha",
			"Mean of exponential used for choosing root attachment times.", 1.0);

	CoalescentWithReassortment coalescentDistr;

	double addProb = 0.5;
	private double alpha;

	@Override
	public void initAndValidate() {
		super.initAndValidate();
		coalescentDistr = coalescentDistrInput.get();
		alpha = alphaInput.get();
	}

	@Override
	public double networkProposal() {
		double logHR;

		if (Randomizer.nextDouble() < addProb) {
			logHR = addRecombination();
			logHR += Math.log((1.0 - addProb) / addProb);
		} else {
			logHR = removeRecombination();
			logHR += Math.log(addProb / (1.0 - addProb));
		}

		return logHR;
	}

	double addRecombination() {
		double logHR = 0.0;
		
		

		List<Integer> possibleSourceEdges = new ArrayList<>();
		for (int i = 0; i < networkEdges.size(); i++) {
			NetworkEdge edge = networkEdges.get(i);
			if (!edge.isRootEdge() && edge.hasSegments.cardinality() >= 2) {
				possibleSourceEdges.add(i);
			}
		}

		NetworkEdge sourceEdge = null;
		double sourceTime = -1.0;

		if (randomlySampleAttachmentEdgeInput.get()) {

			sourceEdge = networkEdges.get(possibleSourceEdges.get(Randomizer.nextInt(possibleSourceEdges.size())));
			sourceTime = Randomizer.nextDouble() * sourceEdge.getLength() + sourceEdge.childNode.getHeight();

			logHR -= Math.log(1.0 / (double) possibleSourceEdges.size()) + Math.log(1.0 / sourceEdge.getLength());
		} else {
			// compute the sum over all possible source edges
			double sumEdgeLengths = 0.0;
			for (Integer i : possibleSourceEdges) {
				sumEdgeLengths += networkEdges.get(i).getLength();
			}

			// Pick a random number between 0 and sum of edge lengths
			double randomEdgeLength = Randomizer.nextDouble() * sumEdgeLengths;
			logHR -= Math.log(1.0 / sumEdgeLengths);
			// pick the source edge as the first edge whose length is greater than the
			// random number
			double passedLength = 0;
			for (Integer i : possibleSourceEdges) {
				passedLength += networkEdges.get(i).getLength();
				if (passedLength > randomEdgeLength) {
					sourceEdge = networkEdges.get(i);
					sourceTime = passedLength - randomEdgeLength + sourceEdge.childNode.getHeight();
					break;
				}
			}

		}

		// Calculate tree intervals
//		System.out.println(network);
		coalescentDistr.intervals.update();
		List<NetworkEvent> networkEventList = coalescentDistr.intervals.getNetworkEventList();

		// Create new reassortment edge
		logHR += addReassortmentEdge(sourceEdge, sourceTime, networkEventList);

		if (logHR == Double.NEGATIVE_INFINITY)
			return Double.NEGATIVE_INFINITY;
		
//		if (networkEdges.size() != network.getEdges().size()) {
//			System.out.println(network);
//			System.out.println("Edge list size: " + networkEdges.size() + ", network edge size: " + network.getEdges().size());
//			
//            throw new RuntimeException("Edge list size mismatch");
//		}

		int nRemovableEdges = (int) networkEdges.stream()
				.filter(e -> !e.isRootEdge())
				.filter(e -> e.childNode.isReassortment()).count();

		logHR += Math.log(1.0 / nRemovableEdges);
		
		return logHR;
	}

	double removeRecombination() {
		double logHR = 0.0;

		List<Integer> removableEdges = new ArrayList<>();
		for (int i = 0; i < networkEdges.size(); i++) {
			NetworkEdge edge = networkEdges.get(i);
			if (!edge.isRootEdge() && edge.childNode.isReassortment() ) {
				removableEdges.add(i);
			}
		}
		
		if (removableEdges.isEmpty())
			return Double.NEGATIVE_INFINITY;

		NetworkEdge edgeToRemove = networkEdges.get(removableEdges.get(Randomizer.nextInt(removableEdges.size())));
		logHR -= Math.log(1.0 / ((double) removableEdges.size()));

		
		// Calculate tree intervals
		coalescentDistr.intervals.update();
		List<NetworkEvent> networkEventList = coalescentDistr.intervals.getNetworkEventList();

		
		NetworkEdge edgeToRemoveSpouse = getSpouseEdge(edgeToRemove);
		NetworkEdge sourceEdge = edgeToRemove.childNode.getChildEdges().get(0);

		// Divert segments away from chosen edge using resimulation
		BitSet segsToDivert = (BitSet) edgeToRemove.hasSegments.clone();

		// Track the current time (start at the bottom of the lowest edge)
		double currentTime = edgeToRemove.childNode.getHeight();

		Integer[] treeChildNodeList = new Integer[network.getSegmentCount()];

		getTreeNodesDown(edgeToRemove, segsToDivert, treeChildNodeList);
		// Prepare for resimulation
		BitSet segsToAdd = (BitSet) segsToDivert.clone();
		// startwith keeping a list of active edges and the segs to Add
		List<NetworkEdge> activeEdges = new ArrayList<>();
		List<BitSet> segsToAddList = new ArrayList<>();

		List<NetworkEdge> inactiveEdges = new ArrayList<>();
		List<BitSet> segsToRemoveList = new ArrayList<>();

		activeEdges.add(edgeToRemoveSpouse);
		segsToAddList.add(segsToAdd);

		inactiveEdges.add(edgeToRemove);
		segsToRemoveList.add((BitSet) segsToDivert.clone());

		logHR += divertSegmentsToAncestors(activeEdges, inactiveEdges, segsToAddList, segsToRemoveList, currentTime,
				networkEventList, false, false);

		if (reconnectSegmentTrees(treeChildNodeList, edgeToRemoveSpouse, segsToDivert))
			return Double.NEGATIVE_INFINITY;

		logHR += cleanEmptyEdgesTopDown();

		if (divertOneSegmentInput.get()) {
			logHR += getLogConditionedSubsetProb(edgeToRemoveSpouse.hasSegments, segsToDivert,
					1.0 / (double) edgeToRemoveSpouse.hasSegments.cardinality());
		} else {
			logHR += getLogConditionedSubsetProb(edgeToRemoveSpouse.hasSegments, segsToDivert, 0.5);
		}


		if (logHR == Double.NEGATIVE_INFINITY)
			return Double.NEGATIVE_INFINITY;

		// HR contribution for reverse move

		if (randomlySampleAttachmentEdgeInput.get()) {
			int nPossibleSourceEdges = 0;
			for (NetworkEdge e : networkEdges) {
				if (!e.isRootEdge() && e.hasSegments.cardinality() >= 2) {
					nPossibleSourceEdges++;
				}
			}

			logHR += Math.log(1.0 / (double) nPossibleSourceEdges) + Math.log(1.0 / sourceEdge.getLength());
		} else {
			double sumEdgeLengths = 0.0;
			for (NetworkEdge e : networkEdges) {
				if (!e.isRootEdge() && e.hasSegments.cardinality() >= 2) {
					sumEdgeLengths += e.getLength();
				}
			}
			logHR += Math.log(1.0 / sumEdgeLengths);
		}



		return logHR;
	}

	
	
	protected double addReassortmentEdge(NetworkEdge sourceEdge, double sourceTime, List<NetworkEvent> networkEventList) {

		double logHR = 0.0;
		
		NetworkNode sourceNode = new NetworkNode();
		sourceNode.setHeight(sourceTime);

		NetworkNode oldSourceEdgeParent = sourceEdge.parentNode;
		oldSourceEdgeParent.removeChildEdge(sourceEdge);

		sourceNode.addChildEdge(sourceEdge);

		NetworkEdge newEdge1 = new NetworkEdge();
		sourceNode.addParentEdge(newEdge1);
		oldSourceEdgeParent.addChildEdge(newEdge1);

		newEdge1.hasSegments = (BitSet) sourceEdge.hasSegments.clone();



		NetworkEdge reassortmentEdge = new NetworkEdge();
		sourceNode.addParentEdge(reassortmentEdge);
		reassortmentEdge.hasSegments = new BitSet();

		// Choose segments to divert to new edge
		BitSet segsToDivert;
		if (divertOneSegmentInput.get()) {
			double prob = 1. / sourceEdge.hasSegments.cardinality();
			segsToDivert = getRandomConditionedSubset(sourceEdge.hasSegments, prob);
			logHR -= getLogConditionedSubsetProb(sourceEdge.hasSegments, segsToDivert, prob);
		} else {
			segsToDivert = getRandomConditionedSubset(sourceEdge.hasSegments);
			logHR -= getLogConditionedSubsetProb(sourceEdge.hasSegments, segsToDivert, 0.5);
		}
		
		networkEdges.add(reassortmentEdge);
		networkEdges.add(newEdge1);
		

		Integer[] treeChildNodeList = new Integer[network.getSegmentCount()];

		getTreeNodesDown(newEdge1, segsToDivert, treeChildNodeList);
		// Prepare for resimulation
		BitSet segsToAdd = (BitSet) segsToDivert.clone();
		// startwith keeping a list of active edges and the segs to Add
		List<NetworkEdge> activeEdges = new ArrayList<>();
		List<BitSet> segsToAddList = new ArrayList<>();

		List<NetworkEdge> inactiveEdges = new ArrayList<>();
		List<BitSet> segsToRemoveList = new ArrayList<>();

		activeEdges.add(reassortmentEdge);
		segsToAddList.add(segsToAdd);

		inactiveEdges.add(newEdge1);
		segsToRemoveList.add((BitSet) segsToDivert.clone());

		logHR += divertSegmentsToAncestors(activeEdges, inactiveEdges, segsToAddList, segsToRemoveList, sourceTime,
				networkEventList, false, false);

		if (reconnectSegmentTrees(treeChildNodeList, reassortmentEdge, segsToDivert))
			return Double.NEGATIVE_INFINITY;

		logHR += cleanEmptyEdgesTopDown();

		return logHR;		

	}

	protected double addReassortmentEdge(NetworkEdge sourceEdge, double sourceTime, NetworkEdge destEdge, double destTime,
			List<NetworkEvent> networkEventList) {

		double logHR = 0.0;

//        System.out.println(network.getExtendedNewick(0));
		boolean sourceisroot = sourceEdge.isRootEdge();
		NetworkNode sourceNode = new NetworkNode();
		sourceNode.setHeight(sourceTime);

		NetworkNode oldSourceEdgeParent = sourceEdge.parentNode;
		if (!sourceisroot)
			oldSourceEdgeParent.removeChildEdge(sourceEdge);
		sourceNode.addChildEdge(sourceEdge);

		NetworkEdge newEdge1 = new NetworkEdge();
		sourceNode.addParentEdge(newEdge1);
		if (!sourceisroot)
			oldSourceEdgeParent.addChildEdge(newEdge1);

		newEdge1.hasSegments = (BitSet) sourceEdge.hasSegments.clone();

		if (destEdge == sourceEdge)
			destEdge = newEdge1;

		NetworkNode destNode = new NetworkNode();
		destNode.setHeight(destTime);

		NetworkNode oldDestEdgeParent = destEdge.parentNode;
		if (oldDestEdgeParent != null) {
			oldDestEdgeParent.removeChildEdge(destEdge);
		}

		destNode.addChildEdge(destEdge);

		NetworkEdge newEdge2 = new NetworkEdge();
		destNode.addParentEdge(newEdge2);

		if (oldDestEdgeParent == null) {
			network.setRootEdge(newEdge2);
		} else {
			oldDestEdgeParent.addChildEdge(newEdge2);
		}

		newEdge2.hasSegments = (BitSet) destEdge.hasSegments.clone();

		NetworkEdge reassortmentEdge = new NetworkEdge();
		sourceNode.addParentEdge(reassortmentEdge);
		destNode.addChildEdge(reassortmentEdge);
		reassortmentEdge.hasSegments = new BitSet();

		// Choose segments to divert to new edge
		BitSet segsToDivert;
		if (divertOneSegmentInput.get()) {
			double prob = 1. / sourceEdge.hasSegments.cardinality();
			segsToDivert = getRandomConditionedSubset(sourceEdge.hasSegments, prob);
			logHR -= getLogConditionedSubsetProb(sourceEdge.hasSegments, segsToDivert, prob);
		} else {
			segsToDivert = getRandomConditionedSubset(sourceEdge.hasSegments);
			logHR -= getLogConditionedSubsetProb(sourceEdge.hasSegments, segsToDivert, 0.5);
		}
		networkEdges.add(reassortmentEdge);
		networkEdges.add(newEdge1);
		networkEdges.add(newEdge2);

		// Use resimulation approach instead of simple divertSegments
		logHR += divertSegmentsWithResimulation(reassortmentEdge, newEdge1, segsToDivert, networkEventList);
		return logHR;
	}


	protected double removeReassortmentEdge(NetworkEdge edgeToRemove, List<NetworkEvent> networkEventList) {
		double logHR = 0.0;

		NetworkEdge edgeToRemoveSpouse = getSpouseEdge(edgeToRemove);

		// Divert segments away from chosen edge using resimulation
		BitSet segsToDivert = (BitSet) edgeToRemove.hasSegments.clone();
		logHR += divertSegmentsWithResimulation(edgeToRemoveSpouse, edgeToRemove, segsToDivert, networkEventList);

		if (divertOneSegmentInput.get()) {
			logHR += getLogConditionedSubsetProb(edgeToRemoveSpouse.hasSegments, segsToDivert,
					1.0 / (double) edgeToRemoveSpouse.hasSegments.cardinality());
		} else {
			logHR += getLogConditionedSubsetProb(edgeToRemoveSpouse.hasSegments, segsToDivert, 0.5);
		}

		return logHR;
	}


	/**
	 * Divert segments from sourceEdge to destEdge using resimulation approach. This
	 * replaces the simple divertSegments() call with resimulation.
	 */
	protected double divertSegmentsWithResimulation(NetworkEdge destEdge, NetworkEdge sourceEdge, BitSet segsToDivert,
			List<NetworkEvent> networkEventList) {
		double logHR = 0.0;

		// Track the current time (start at the bottom of the lowest edge)
		double currentTime = destEdge.childNode.getHeight();

		Integer[] treeChildNodeList = new Integer[network.getSegmentCount()];

		getTreeNodesDown(sourceEdge, segsToDivert, treeChildNodeList);
		// Prepare for resimulation
		BitSet segsToAdd = (BitSet) segsToDivert.clone();
		// startwith keeping a list of active edges and the segs to Add
		List<NetworkEdge> activeEdges = new ArrayList<>();
		List<BitSet> segsToAddList = new ArrayList<>();

		List<NetworkEdge> inactiveEdges = new ArrayList<>();
		List<BitSet> segsToRemoveList = new ArrayList<>();

		activeEdges.add(destEdge);
		segsToAddList.add(segsToAdd);

		inactiveEdges.add(sourceEdge);
		segsToRemoveList.add((BitSet) segsToDivert.clone());

		logHR += divertSegmentsToAncestors(activeEdges, inactiveEdges, segsToAddList, segsToRemoveList, currentTime,
				networkEventList, true, true);

		if (reconnectSegmentTrees(treeChildNodeList, destEdge, segsToDivert))
			return Double.NEGATIVE_INFINITY;

		logHR += cleanEmptyEdgesTopDown();

		return logHR;
	}
}
