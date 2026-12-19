package coalre.operators;

import beast.base.core.Input;
import beast.base.core.Log;
import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.Tree;
import beast.base.inference.Operator;
import beast.base.util.Randomizer;
import coalre.network.Network;
import coalre.network.NetworkEdge;
import coalre.network.NetworkNode;

import java.util.ArrayList;
import java.util.BitSet;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

public abstract class NetworkOperator extends Operator {

    public Input<Network> networkInput = new Input<>("network",
            "Network on which to operate",
            Input.Validate.REQUIRED);

    public Input<List<Tree>> segmentTreesInput = new Input<>("segmentTree",
            "Segment tree associated with network.",
            new ArrayList<>());

    protected Network network;
    protected List<Tree> segmentTrees;
    int[] segmentTreeMap;
    
	protected BitSet segmentsChanged = new BitSet();
	
	


    @Override
    public void initAndValidate() {
        network = networkInput.get();
        segmentTrees = segmentTreesInput.get();

        if (segmentTrees.isEmpty()) {
            Log.warning.println("Warning: no segment trees provided to " +
                    "network operator " + getID() + ".");
        } else {
            if (segmentTrees.size() != network.getSegmentCount())
                throw new IllegalArgumentException("Number of segment trees provided " +
                        "to operator must match number of segments in network.");
            // ensure the order of the segment trees is correct
            segmentTreeMap = new int[network.getSegmentCount()];
            
            if (network.segmentNames==null) {
            	network.segmentNames=new String[segmentTreesInput.get().size()];
            	for (int j = 0; j < segmentTreesInput.get().size(); j++) {
            		network.segmentNames[j] = segmentTreesInput.get().get(j).getID();
            	}
            }
            
            int c=0;
            for (int i = 0; i < network.getSegmentCount(); i++) {
            	for (int j = 0; j < segmentTreesInput.get().size(); j++) {
            		if (segmentTreesInput.get().get(j).getID().contentEquals(network.segmentNames[i])) {
            			segmentTreeMap[i] = j;
            			c++;
            		}
            	}
            }
            if (c!=network.getSegmentCount()) {
            	throw new IllegalArgumentException("not all segments found");
            }         
            

        }

    }

//    static int count = 0;

    public double proposal() {
		if (network.segmentTreesNeedInit) {			
			System.out.println("restore segment trees in first move");
			// update all segment trees			
            for (int segIdx=0; segIdx<segmentTrees.size(); segIdx++)
          		network.updateSegmentTree(segmentTrees.get(segmentTreeMap[segIdx]), segmentTreeMap[segIdx]); 
            
            network.segmentTreesNeedInit = false;
			return Double.POSITIVE_INFINITY;
		}


//        count += 1;
//
//        System.out.println("count = " + count);
    	
//        System.out.println(network);
        
//        for (int segIdx=0; segIdx<segmentTrees.size(); segIdx++)
//            System.out.println(segmentTrees.get(segIdx) +";");
//        System.out.println("=========");

//        String[] trees = new String[segmentTrees.size()];
//        if (this instanceof TipReheight) {
//            if (((TipReheight) this).taxonsetInput.get().getTaxonId(0).contentEquals("RVA/1070/Thailand|2013-01-01")) {
//                System.out.println(network);
//                for (int i =0; i < segmentTrees.size(); i++) {
//                    trees[i] = segmentTrees.get(i) + ";";
//                }
//            }
//        }
    	// set segmentsChanged to true
//        segmentsChanged.set(0, network.getSegmentCount(), true);

        double logHR = 0.0;
//        try {
        	logHR += networkProposal();
//        } catch (Exception e) {
//            Log.warning.println("re-initialize segment tree map");
//            e.printStackTrace();
//            // update segment trees and return Double.NEGATIVE_INFINITY
//            for (int segIdx=0; segIdx<segmentTrees.size(); segIdx++)
//          		network.updateSegmentTree(segmentTrees.get(segmentTreeMap[segIdx]), segmentTreeMap[segIdx]);            
//        }

//        if (logHR>Double.NEGATIVE_INFINITY) {
//            for (int segIdx=0; segIdx<segmentTrees.size(); segIdx++)
//            	if (segmentsChanged.get(segIdx))
//            		network.updateSegmentTree(segmentTrees.get(segmentTreeMap[segIdx]), segmentTreeMap[segIdx]);
//        }



//        if (this instanceof TipReheight) {
//            if (((TipReheight) this).taxonsetInput.get().getTaxonId(0).contentEquals("RVA/1070/Thailand|2013-01-01")) {
//                System.out.println("\n\n\n\n\n\n\n\n\n\n\n\n\n");
//                for (int i =0; i < segmentTrees.size(); i++) {
//                    System.out.println(segmentTrees.get(i).getID());
//                    System.out.println(trees[i]);
//                    System.out.println(segmentTrees.get(i) + ";");
//                }
//                System.out.println(network);
//
//                System.out.println("\n=========");
//            }
//        }

        
//        System.out.println(getID());
//        System.out.println(network);
        
//        System.out.println(network);
//        System.out.println(".............");
//        
//        for (int segIdx=0; segIdx<segmentTrees.size(); segIdx++)
//            System.out.println(segmentTrees.get(segIdx) +";");


        return logHR;
    }

    /**
     * Flag a segment tree node whose child set a proposal has just changed.
     *
     * <p>Node.addChild()/removeChild() raise no dirty flag at all, and Node.setHeight()
     * raises only IS_DIRTY. A plain TreeLikelihood tolerates that, because it also compares
     * each branch length against its cached value and so notices the change anyway. A
     * likelihood that caches topology-derived structures has no such fallback: mixedEMAT's
     * per-node pattern maps, for instance, are rebuilt only where dirtyOf[nr] > 1, so an
     * unflagged restructuring leaves them describing the previous topology.
     *
     * <p>Only the nodes that actually changed are flagged. Branches that merely move a
     * height flag nothing, and ancestors are reached by the likelihood's own upward
     * propagation, so cached state is reused everywhere it is still valid.
     */
    protected static void markTopologyChanged(Node... nodes) {
        for (Node node : nodes)
            if (node != null)
                node.makeDirty(Tree.IS_FILTHY);
    }

    /**
     * Segment tree maintenance, shared by every operator that diverts segments.
     *
     * <p>These methods were duplicated, statement for statement, in DivertSegmentOperator
     * and DivertSegmentAndResimulate, which sit on different branches of the hierarchy.
     * They are kept here, in their common ancestor, so the two cannot drift apart.
     * divertSegments() is deliberately NOT here: its two versions genuinely differ.
     */

	protected boolean reconnectSegmentTrees(Integer[] treeChildNodeList, NetworkEdge destEdge, BitSet segsToDivert) {

		List<NetworkNode> targetNodeIndices = new ArrayList<>();
		for (int i = 0; i < network.getSegmentCount(); i++)
			targetNodeIndices.add(null);
		Integer[] newTargetNode = new Integer[network.getSegmentCount()];
		Double[] newNodeHeights = new Double[network.getSegmentCount()];

		getTreeNodes(destEdge, segsToDivert, targetNodeIndices, newTargetNode, newNodeHeights, treeChildNodeList);

		// update the corresponding tree
		for (int i = 0; i < network.getSegmentCount(); i++) {

			if (treeChildNodeList[i] != null && newTargetNode[i] != null) {
				Node startChild = segmentTrees.get(i).getNode(treeChildNodeList[i]);
				if (startChild.isRoot())
					continue;
				
				Node oldParent = startChild.getParent();
				Node newSibling = segmentTrees.get(i).getNode(newTargetNode[i]);

				if (oldParent.isRoot()) {

					if (oldParent==newSibling) {
						oldParent.setHeight(newNodeHeights[i]);
					}else if (newSibling.getParent()==oldParent) {
						oldParent.setHeight(newNodeHeights[i]);
					}else {

						// the node that will become the new root
						Node oldSibling = oldParent.getChild(0).getNr() == treeChildNodeList[i] ? oldParent.getChild(1) : oldParent.getChild(0);
						
						int prevNumberNewRoot = oldSibling.getNr();
						int rootNumber = segmentTrees.get(i).getRoot().getNr();
						double newRootHeight = oldSibling.getHeight();
						
						// update the segmentIndices of the network node
						if (targetNodeIndices.get(i).segmentIndices == null)
							targetNodeIndices.get(i).segmentIndices = new int[network.getSegmentCount()];
						targetNodeIndices.get(i).segmentIndices[i] = prevNumberNewRoot;

						updatePreviousRootNumber(i, network.getRootEdge().childNode, rootNumber, newRootHeight);
						
						Node newGrandParent = newSibling.getParent();
						newGrandParent.removeChild(newSibling);
						newGrandParent.addChild(oldParent);
						oldParent.addChild(newSibling);
						// do the corresponding tree move
						oldParent.removeChild(oldSibling);
						oldParent.setHeight(newNodeHeights[i]);
						oldSibling.setParent(null);
						
						segmentTrees.get(i).setRoot(oldSibling);
						markTopologyChanged(newGrandParent, oldParent, oldSibling);
					}
					
				}else {
					Node oldGrandParent = oldParent.getParent();
					Node oldSibling = oldParent.getChild(0).getNr() == treeChildNodeList[i] ? oldParent.getChild(1) : oldParent.getChild(0);
					Node newGrandParent = newSibling.getParent();
					
					if (newGrandParent==oldParent) {
						oldParent.setHeight(newNodeHeights[i]);
					}else if (oldGrandParent==newGrandParent) {
						if (oldParent==newSibling) {
							throw new IllegalArgumentException("oldParent==newSibling " + oldParent.getHeight() + " " + newSibling.getHeight());
						}
						
						
//						System.out.println(network.getExtendedNewickVerbose());
//						System.out.println(newGrandParent.getHeight());
//						System.out.println(i);
//						System.out.println(segmentTrees.get(i) +";");

						newGrandParent.removeChild(newSibling);
						oldParent.removeChild(oldSibling);
						newGrandParent.addChild(oldSibling);
						
						oldParent.addChild(newSibling);
						markTopologyChanged(newGrandParent, oldParent);
						oldParent.setHeight(newNodeHeights[i]);
						
//						System.out.println(segmentTrees.get(i) +";");
						
//						System.exit(0);
						// TODO
//						System.out.println("do nothing "  + oldParent.getHeight() + " " + newNodeHeights[i]);
						
//						return true;
//						throw new IllegalArgumentException("do nothing " + oldParent.getHeight() + " " + newNodeHeights[i]);
						
					}else {
						
	//					System.out.println(oldGrandParent.getHeight());
						oldGrandParent.removeChild(oldParent);
						oldGrandParent.addChild(oldSibling);
						if (newGrandParent==null) {
							// changing the root node also changes the node number
							// which is an issue here 
							oldParent.setParent(null);
							
							int prevRootNumber = oldParent.getNr();
							double oldRootHeight = segmentTrees.get(i).getRoot().getHeight();
							
							// find the network node corresponding to the old root height
							// and change the corresponding segment index
							updatePreviousRootNumber(i,targetNodeIndices.get(i), prevRootNumber, oldRootHeight);
													oldParent.removeChild(oldSibling);
							oldParent.addChild(newSibling);
							oldParent.setHeight(newNodeHeights[i]);

							segmentTrees.get(i).setRoot(oldParent);
							markTopologyChanged(oldGrandParent, oldParent);
							
							// update the segmentIndices of the network node
							if (targetNodeIndices.get(i).segmentIndices == null)
								targetNodeIndices.get(i).segmentIndices = new int[network.getSegmentCount()];
							targetNodeIndices.get(i).segmentIndices[i] = oldParent.getNr();
							
//							
	
						}else {
//							System.out.println("basicmove " + newGrandParent.getHeight() + " " + oldGrandParent.getHeight() + " " + oldParent.getHeight() + " " + newNodeHeights[i]);
							newGrandParent.removeChild(newSibling);
							oldParent.removeChild(oldSibling);
							newGrandParent.addChild(oldParent);
							oldParent.addChild(newSibling);
							markTopologyChanged(oldGrandParent, newGrandParent, oldParent);
							oldParent.setHeight(newNodeHeights[i]);
						}
					}
				}
//
//				
//				
//				
//				System.out.println(segmentTrees.get(i) +";");
//				System.out.println("Updated segment tree " + i);
			}

		}	
		return false;
	}

	protected void updatePreviousRootNumber(int i, NetworkNode n, int prevRootNumber, double oldRootHeight) {
		if (n.getHeight()<oldRootHeight) {
			return;
		}
		
		if (n.isCoalescence()) {
			if (n.getHeight() == oldRootHeight) {
				// update the segment index
				if (n.segmentIndices == null)
					n.segmentIndices = new int[network.getSegmentCount()];
				n.segmentIndices[i] = prevRootNumber;
				return;
			}
			
			if (n.getChildEdges().get(0).hasSegments.get(i))
				updatePreviousRootNumber(i, n.getChildEdges().get(0).childNode, prevRootNumber, oldRootHeight);
			if (n.getChildEdges().get(1).hasSegments.get(i))
				updatePreviousRootNumber(i, n.getChildEdges().get(1).childNode, prevRootNumber, oldRootHeight);
		} else if (n.isReassortment()) {
			updatePreviousRootNumber(i, n.getChildEdges().get(0).childNode, prevRootNumber, oldRootHeight);
		}
		return;
	}

	protected Integer getTreeNodeIndex(NetworkEdge edge, int segIdx) {
		if (edge.childNode.isLeaf()) {
			return edge.childNode.segmentIndices[segIdx];
		} else if (edge.childNode.isReassortment()) {
			return getTreeNodeIndex(edge.childNode.getChildEdges().get(0), segIdx);
		} else {
			if (edge.childNode.segmentIndices != null && 
					edge.childNode.getChildEdges().get(0).hasSegments.get(segIdx) && 
					edge.childNode.getChildEdges().get(1).hasSegments.get(segIdx)) {
				return edge.childNode.segmentIndices[segIdx];
			}
			return edge.childNode.getChildEdges().get(0).hasSegments.get(segIdx)
					? getTreeNodeIndex(edge.childNode.getChildEdges().get(0), segIdx)
					: getTreeNodeIndex(edge.childNode.getChildEdges().get(1), segIdx);
		}
	}

	protected void getTreeNodes(NetworkEdge edge, BitSet segsToRemove, List<NetworkNode> targetNodeIndices,
			Integer[] treeNodeList, Double[] nodeHeightList, Integer[] treeChildNodeList) {
		segsToRemove = (BitSet) segsToRemove.clone();
		segsToRemove.and(edge.hasSegments);

		if (segsToRemove.isEmpty())
			return;

		if (edge.isRootEdge())
			return;

		if (edge.parentNode.isReassortment()) {

			getTreeNodes(edge.parentNode.getParentEdges().get(0), segsToRemove, targetNodeIndices, treeNodeList,
					nodeHeightList, treeChildNodeList);
			getTreeNodes(edge.parentNode.getParentEdges().get(1), segsToRemove, targetNodeIndices, treeNodeList,
					nodeHeightList, treeChildNodeList);

		} else {
			if (segmentTrees.size() > 0) {
				BitSet sibSegs = getSisterEdge(edge).hasSegments;

				if (segmentTrees.size() > 0) {
					for (int segIdx = 0; segIdx < segsToRemove.length(); segIdx++) {
						
						if (segsToRemove.get(segIdx) && sibSegs.get(segIdx)) {
							nodeHeightList[segIdx] = edge.parentNode.getHeight();
							treeNodeList[segIdx] = getTreeNodeIndex(getSisterEdge(edge), segIdx);
							targetNodeIndices.set(segIdx, edge.parentNode);
							
							if (edge.parentNode.segmentIndices == null)
								edge.parentNode.segmentIndices = new int[network.getSegmentCount()];
							try {
							edge.parentNode.segmentIndices[segIdx] = segmentTrees.get(segIdx)
									.getNode(treeChildNodeList[segIdx]).getParent().getNr();
							}catch (Exception e) {
								System.out.println(segmentTrees.get(segIdx)
									.getNode(treeChildNodeList[segIdx]).getHeight());
								System.out.println(treeChildNodeList[segIdx]);
								System.out.println("Error in segment tree " + segIdx + " " + edge.parentNode.getHeight());
								System.out.println(network.getExtendedNewick(segIdx));
								System.out.println(segmentTrees.get(segIdx) + ";");
								System.exit(0);
							}
							segsToRemove.set(segIdx, false);
						}
					}
				}

			}

			getTreeNodes(edge.parentNode.getParentEdges().get(0), segsToRemove, targetNodeIndices, treeNodeList,
					nodeHeightList, treeChildNodeList);

		}

		return;
	}

	protected void getTreeNodesDown(NetworkEdge edge, BitSet segsToRemove, Integer[] treeNodeList) {
		if (segmentTrees.size() == 0) {
			return;
		}
			
		segsToRemove = (BitSet) segsToRemove.clone();
		segsToRemove.and(edge.hasSegments);

		if (segsToRemove.isEmpty())
			return;
		
		if (edge.childNode.isReassortment()) {
			getTreeNodesDown(edge.childNode.getChildEdges().get(0), segsToRemove, treeNodeList);
		} else if (edge.childNode.isCoalescence()) { // check if this node corresponds to the tree node
			if (segmentTrees.size() > 0 && edge.childNode.segmentIndices != null) {
				for (int segIdx = 0; segIdx < segsToRemove.length(); segIdx++) {
					// get the corresponding tree node
					if (segsToRemove.get(segIdx) && 
							edge.childNode.getChildEdges().get(0).hasSegments.get(segIdx) && 
							edge.childNode.getChildEdges().get(1).hasSegments.get(segIdx)) {
						
						treeNodeList[segIdx] = edge.childNode.segmentIndices[segIdx];
						
//						System.out.println(segIdx + " " + edge.childNode.getHeight());

						// set bitset to false
						segsToRemove.set(segIdx, false);
					}
				}
			}

			getTreeNodesDown(edge.childNode.getChildEdges().get(0), segsToRemove, treeNodeList);
			getTreeNodesDown(edge.childNode.getChildEdges().get(1), segsToRemove, treeNodeList);

		} else {
			// loop over the segsToRemove Left and update the Tree Nodes
			for (int segIdx = 0; segIdx < segsToRemove.length(); segIdx++) {
				if (segsToRemove.get(segIdx)) {
					treeNodeList[segIdx] = edge.childNode.segmentIndices[segIdx];
				}
			}
		}

		return;
	}

    /**
     * Propose a new network state.  The network state will be
     * used to update the segment trees once the network proposal
     * is complete.
     *
     * @return log of HR for proposal.
     */
    protected abstract double networkProposal();

    /**
     * Retrieve sister of given edge
     * @param childEdge child edge
     * @return sister of given child edge
     */
    protected NetworkEdge getSisterEdge(NetworkEdge childEdge) {
        int idx = childEdge.parentNode.getChildEdges().indexOf(childEdge);
        int otherIdx = (idx + 1) % 2;

        return childEdge.parentNode.getChildEdges().get(otherIdx);
    }

    /**
     * Retrieve spouse of given edge
     * @param parentEdge parent edge
     * @return spouse of given parent edge
     */
    protected NetworkEdge getSpouseEdge(NetworkEdge parentEdge) {
        int idx = parentEdge.childNode.getParentEdges().indexOf(parentEdge);
        int otherIdx = (idx + 1) % 2;

        return parentEdge.childNode.getParentEdges().get(otherIdx);
    }

    /**
     * Chooses a number of segments from a subset of the provided source segments.
     * A first segment is chosen uniformly at random will definitely be included in the subset.
     * Another segment chosen uniformly at random will not be included in the subset.
     * Each of the remaining segments are included in the subset with probability 0.5.
     *
     * @param sourceSegments set of segments from which to choose
     * @return the segment subset or null if conditional subsetting is impossible.
     */
    protected BitSet getRandomConditionedSubset(BitSet sourceSegments) {

        if (sourceSegments.cardinality()<2)
            return null;

        BitSet destSegments = new BitSet();

        do {
            destSegments.clear();

            for (int segIdx = sourceSegments.nextSetBit(0); segIdx != -1;
                 segIdx = sourceSegments.nextSetBit(segIdx + 1)) {

                if (Randomizer.nextBoolean())
                    destSegments.set(segIdx);
            }

        } while (destSegments.cardinality() == 0
                || destSegments.cardinality() == sourceSegments.cardinality());

        return destSegments;
    }

    /**
     * Compute the probability of choosing a particular subset of source segments
     * using the getRandomConditionedSubset method.
     *
     * @param sourceSegments set of segments used as the argument to getRandomConditionedSubset
     * @return log probability of subset
     */
    protected double getLogConditionedSubsetProb(BitSet sourceSegments) {

        if (sourceSegments.cardinality()<2)
            return Double.NEGATIVE_INFINITY;

        return sourceSegments.cardinality()*Math.log(0.5)
                - Math.log(1.0 - 2.0*Math.pow(0.5, sourceSegments.cardinality()));
    }
    
    public void replace(final NetworkNode node, final NetworkEdge child, final NetworkEdge replacement) {
    	node.removeChildEdge(child);
    	node.addChildEdge(replacement);
    }

    /**
     * Will be used in the next version of BEAST to prevent date trait cloning
     * from breaking the BEAuti model.
     */

    /* ------------------------------------------------------------------ */
    /* Bounded-reach ("local") add/remove: shared reachability predicate.  */
    /* ------------------------------------------------------------------ */

    /**
     * The network as it looks once a given reassortment edge has been spliced
     * out, i.e. the state the reverse "add" move acts on.
     *
     * Removing a reassortment edge deletes two nodes - the reassortment node
     * below it and the coalescent node above it - and each deletion merges two
     * edges into one.  This view applies those merges without mutating the
     * network, so reachability can be measured against the same edge budget the
     * forward add move used.
     */
    protected final class MergedView {
        private final NetworkNode removedChild, removedParent;
        private final Map<NetworkEdge, NetworkEdge> representative = new HashMap<>();
        private final Map<NetworkEdge, List<NetworkEdge>> membersOf = new HashMap<>();

        MergedView(NetworkEdge edgeToRemove) {
            removedChild = edgeToRemove.childNode;
            removedParent = edgeToRemove.parentNode;

            List<NetworkEdge> sourceParts = new ArrayList<>();
            sourceParts.add(removedChild.getChildEdges().get(0));
            sourceParts.add(getSpouseEdge(edgeToRemove));

            List<NetworkEdge> destParts = new ArrayList<>();
            destParts.add(getSisterEdge(edgeToRemove));
            destParts.add(removedParent.getParentEdges().get(0));

            if (Collections.disjoint(sourceParts, destParts)) {
                define(sourceParts);
                define(destParts);
            } else {
                // source and destination were the same edge: it all merges into one
                List<NetworkEdge> all = new ArrayList<>(sourceParts);
                all.addAll(destParts);
                define(all);
            }
        }

        private void define(List<NetworkEdge> parts) {
            List<NetworkEdge> unique = new ArrayList<>();
            for (NetworkEdge e : parts)
                if (!unique.contains(e))
                    unique.add(e);
            NetworkEdge rep = unique.get(0);
            for (NetworkEdge e : unique)
                representative.put(e, rep);
            membersOf.put(rep, unique);
        }

        /** The merged edge the given edge forms part of. */
        NetworkEdge of(NetworkEdge edge) {
            NetworkEdge rep = representative.get(edge);
            return rep == null ? edge : rep;
        }

        private List<NetworkEdge> members(NetworkEdge rep) {
            List<NetworkEdge> m = membersOf.get(rep);
            return m == null ? Collections.singletonList(rep) : m;
        }

        private boolean isRemoved(NetworkNode node) {
            return node == removedChild || node == removedParent;
        }

        /** Node above the merged edge, or null if it is the root edge. */
        NetworkNode parentOf(NetworkEdge rep) {
            for (NetworkEdge e : members(rep))
                if (!isRemoved(e.parentNode))
                    return e.parentNode;
            return null;
        }

        /** Node below the merged edge. */
        NetworkNode childOf(NetworkEdge rep) {
            for (NetworkEdge e : members(rep))
                if (!isRemoved(e.childNode))
                    return e.childNode;
            return members(rep).get(0).childNode;
        }
    }

    /**
     * True iff a bounded-reach add move, acting on the state that results from
     * removing edgeToRemove, could have created it - that is, iff the edge's
     * destination is reachable from its source within edgeDistance edges.
     *
     * This is evaluated on the merged view rather than on the current network:
     * adding a reassortment edge inserts two nodes, so any path crossing one of
     * those splits would otherwise be charged an extra edge and the forward and
     * reverse proposal counts would disagree.  The resulting bias grows as the
     * edge budget shrinks.
     */
    protected boolean isLocallyRemovable(NetworkEdge edgeToRemove, int edgeDistance) {
        MergedView view = new MergedView(edgeToRemove);
        NetworkEdge source = view.of(edgeToRemove.childNode.getChildEdges().get(0));
        NetworkEdge dest = view.of(getSisterEdge(edgeToRemove));

        Set<NetworkEdge> reachable = new HashSet<>();
        reachableUp(view, source, reachable, edgeDistance, edgeToRemove.childNode.getHeight());
        return reachable.contains(dest);
    }

    private void reachableUp(MergedView view, NetworkEdge current, Set<NetworkEdge> out,
                             int remaining, double minHeight) {
        remaining--;

        NetworkNode parent = view.parentOf(current);
        if (parent == null) {                      // root edge of the merged network
            out.add(current);
            return;
        }
        if (remaining < 0 || parent.getHeight() < minHeight)
            return;
        out.add(current);

        if (parent.isCoalescence()) {
            for (NetworkEdge childEdge : parent.getChildEdges()) {
                NetworkEdge sister = view.of(childEdge);
                if (sister != current)
                    reachableDown(view, sister, out, remaining, minHeight);
            }
            reachableUp(view, view.of(parent.getParentEdges().get(0)), out, remaining, minHeight);
        } else {
            reachableUp(view, view.of(parent.getParentEdges().get(0)), out, remaining, minHeight);
            reachableUp(view, view.of(parent.getParentEdges().get(1)), out, remaining, minHeight);
        }
    }

    private void reachableDown(MergedView view, NetworkEdge current, Set<NetworkEdge> out,
                               int remaining, double minHeight) {
        remaining--;

        NetworkNode parent = view.parentOf(current);
        if (parent == null || remaining < 0 || parent.getHeight() < minHeight)
            return;
        out.add(current);

        NetworkNode child = view.childOf(current);
        if (child.isCoalescence()) {
            reachableDown(view, view.of(child.getChildEdges().get(0)), out, remaining, minHeight);
            reachableDown(view, view.of(child.getChildEdges().get(1)), out, remaining, minHeight);
        } else if (child.isReassortment()) {
            reachableDown(view, view.of(child.getChildEdges().get(0)), out, remaining, minHeight);
        }
    }

    public boolean notCloneable() {
        return true;
    }
}
